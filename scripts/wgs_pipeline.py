#!/usr/bin/env python3
"""
Nanopore bacterial WGS pipeline: barcode merge -> chopper QC -> Flye -> contig
extraction -> Proovframe frameshift correction -> one summary table.

Every command writes files under --outdir and prints only short status lines.
Tools are run from their own conda environments (chopper, flye, diamond);
nothing needs to be activated beforehand.

Usage (see SKILL.md for the full workflow):
  python wgs_pipeline.py setup
  python wgs_pipeline.py samplesheet --input-dir fastq_pass --output samples.csv
  python wgs_pipeline.py qc        --input-dir fastq_pass --outdir results --samplesheet samples.csv --min-quality 12 --threads 16
  python wgs_pipeline.py assemble  --outdir results --threads 16
  python wgs_pipeline.py contigs   --outdir results
  python wgs_pipeline.py extract   --outdir results --samples Lj03 --contig contig_1=chromosome --contig contig_2=plasmid
  python wgs_pipeline.py proovframe --outdir results --samples Lj03 --reference refs/L_jensenii.faa --labels chromosome --threads 16
  python wgs_pipeline.py summary   --outdir results
"""

import argparse
import csv
import datetime
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

# --------------------------------------------------------------------------
# Conda environments (names and packages follow the lab protocol)
# --------------------------------------------------------------------------
ENVS = {
    "chopper": {"packages": ["chopper", "seqkit"], "tools": ["chopper", "seqkit"]},
    "flye": {"packages": ["flye"], "tools": ["flye"]},
    "diamond": {"packages": ["diamond", "proovframe"], "tools": ["diamond", "proovframe"]},
}

FASTQ_PATTERNS = ("*.fastq.gz", "*.fq.gz")
BARCODE_DIR_RE = re.compile(r"^barcode\d+$")
SAMPLE_NAME_RE = re.compile(r"^[A-Za-z0-9._-]+$")
INFO_FILE = "sample_info.json"


class PipelineError(Exception):
    pass


def die(msg):
    print(f"ERROR: {msg}", file=sys.stderr)
    sys.exit(1)


def now():
    return datetime.datetime.now().isoformat(timespec="seconds")


# --------------------------------------------------------------------------
# Conda helpers
# --------------------------------------------------------------------------
_ENV_CACHE = None


def conda_exe():
    for exe in ("mamba", "conda"):
        p = shutil.which(exe)
        if p:
            return p
    raise PipelineError("Neither mamba nor conda found on PATH.")


def conda_envs():
    global _ENV_CACHE
    if _ENV_CACHE is None:
        conda = shutil.which("conda") or conda_exe()
        out = subprocess.run([conda, "env", "list", "--json"], capture_output=True, text=True, check=True)
        _ENV_CACHE = {Path(p).name: Path(p) for p in json.loads(out.stdout)["envs"]}
    return _ENV_CACHE


def env_prefix(env):
    prefix = conda_envs().get(env)
    if prefix is None:
        raise PipelineError(
            f"Conda environment '{env}' not found. Run: python wgs_pipeline.py setup"
        )
    return prefix


def tool_path(env, tool):
    p = env_prefix(env) / "bin" / tool
    if not p.exists():
        raise PipelineError(
            f"'{tool}' not found in conda env '{env}' ({p}). Run: python wgs_pipeline.py setup"
        )
    return str(p)


def env_vars(env):
    """Environment with the conda env's bin first on PATH (needed e.g. for proovframe -> diamond)."""
    e = os.environ.copy()
    e["PATH"] = f"{env_prefix(env) / 'bin'}{os.pathsep}{e.get('PATH', '')}"
    return e


def run(cmd, log_file, env=None, shell=False, stdout_file=None):
    """Run a command, logging stderr (and stdout unless redirected). Stop with an error on failure."""
    log_file = Path(log_file)
    log_file.parent.mkdir(parents=True, exist_ok=True)
    printable = cmd if isinstance(cmd, str) else " ".join(str(c) for c in cmd)
    with open(log_file, "a") as log:
        log.write(f"\n[{now()}] $ {printable}\n")
        log.flush()
        out_handle = open(stdout_file, "w") if stdout_file else log
        try:
            res = subprocess.run(
                cmd, stdout=out_handle, stderr=log, env=env, shell=shell,
                executable="/bin/bash" if shell else None,
            )
        finally:
            if stdout_file:
                out_handle.close()
    if res.returncode != 0:
        tail = "".join(open(log_file).readlines()[-25:])
        raise PipelineError(
            f"Command failed (exit {res.returncode}): {printable}\n"
            f"Last lines of {log_file}:\n{tail}"
        )


# --------------------------------------------------------------------------
# Sample bookkeeping
# --------------------------------------------------------------------------
def info_path(outdir, sample):
    return Path(outdir) / sample / INFO_FILE


def load_info(outdir, sample):
    p = info_path(outdir, sample)
    if not p.exists():
        raise PipelineError(f"No {INFO_FILE} for sample '{sample}' in {outdir}. Run 'qc' first.")
    return json.loads(p.read_text())


def save_info(outdir, sample, info):
    p = info_path(outdir, sample)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(info, indent=2))


def all_samples(outdir):
    outdir = Path(outdir)
    if not outdir.is_dir():
        raise PipelineError(f"Output directory not found: {outdir}")
    return sorted(p.parent.name for p in outdir.glob(f"*/{INFO_FILE}"))


def select_samples(outdir, requested):
    available = all_samples(outdir)
    if not available:
        raise PipelineError(f"No samples found in {outdir}. Run 'qc' first.")
    if not requested or requested == ["all"]:
        return available
    missing = [s for s in requested if s not in available]
    if missing:
        raise PipelineError(f"Unknown sample(s): {', '.join(missing)}. Available: {', '.join(available)}")
    return requested


def find_barcode_dirs(input_dir):
    input_dir = Path(input_dir)
    if not input_dir.is_dir():
        raise PipelineError(f"Input directory not found: {input_dir}")
    dirs = sorted(p for p in input_dir.iterdir() if p.is_dir() and BARCODE_DIR_RE.match(p.name))
    if not dirs:
        raise PipelineError(
            f"No barcodeNN folders in {input_dir}. Point --input-dir at the folder that contains "
            f"barcode01/, barcode02/, ... (usually fastq_pass/)."
        )
    return dirs


def read_samplesheet(path):
    """CSV with columns barcode,sample[,reference]. Returns {barcode: {'sample':..., 'reference':...}}."""
    path = Path(path)
    if not path.exists():
        raise PipelineError(f"Samplesheet not found: {path}")
    with open(path, newline="", encoding="utf-8-sig") as fh:
        sample_rows = list(csv.DictReader(fh))
    if not sample_rows or not {"barcode", "sample"} <= set(sample_rows[0].keys()):
        raise PipelineError(f"Samplesheet {path} must have header columns: barcode,sample (optional: reference)")
    mapping, seen = {}, set()
    for i, row in enumerate(sample_rows, start=2):
        bc = (row.get("barcode") or "").strip()
        name = (row.get("sample") or "").strip()
        if not bc:
            continue
        if re.fullmatch(r"\d+", bc):  # allow "3" or "03"
            bc = f"barcode{int(bc):02d}"
        if not BARCODE_DIR_RE.match(bc):
            raise PipelineError(f"Samplesheet line {i}: barcode '{bc}' should look like barcode03")
        if not name:
            name = bc
        if not SAMPLE_NAME_RE.match(name):
            raise PipelineError(
                f"Samplesheet line {i}: sample name '{name}' may only contain letters, digits, '.', '_' or '-' (no spaces)"
            )
        if name in seen:
            raise PipelineError(f"Samplesheet line {i}: sample name '{name}' is used twice")
        if bc in mapping:
            raise PipelineError(f"Samplesheet line {i}: barcode '{bc}' is listed twice")
        seen.add(name)
        ref = (row.get("reference") or "").strip()
        if ref:
            ref_path = Path(ref)
            if not ref_path.is_absolute():  # relative paths are relative to the samplesheet
                ref_path = (path.parent / ref_path).resolve()
            if not ref_path.exists():
                print(f"WARNING: samplesheet line {i}: reference {ref_path} does not exist (needed at the proovframe step)",
                      file=sys.stderr)
            ref = str(ref_path)
        mapping[bc] = {"sample": name, "reference": ref}
    return mapping


# --------------------------------------------------------------------------
# Read statistics
# --------------------------------------------------------------------------
def n50(lengths):
    if not lengths:
        return 0
    lengths = sorted(lengths, reverse=True)
    half, acc = sum(lengths) / 2, 0
    for length in lengths:
        acc += length
        if acc >= half:
            return length
    return 0


def fastq_stats(path, threads):
    """Read count, total bases, N50, mean length. Uses seqkit if present, else pure Python."""
    try:
        seqkit = tool_path("chopper", "seqkit")
        out = subprocess.run(
            [seqkit, "stats", "-a", "-T", "-j", str(threads), str(path)],
            capture_output=True, text=True, check=True,
        ).stdout.strip().splitlines()
        row = dict(zip(out[0].split("\t"), out[1].split("\t")))
        return {
            "reads": int(row["num_seqs"]),
            "bases": int(row["sum_len"]),
            "n50": int(float(row["N50"])),
            "mean_length": round(float(row["avg_len"]), 1),
        }
    except (PipelineError, subprocess.CalledProcessError, KeyError, IndexError):
        lengths = []
        with gzip.open(path, "rt") as fh:
            for i, line in enumerate(fh):
                if i % 4 == 1:
                    lengths.append(len(line.rstrip("\n")))
        total = sum(lengths)
        return {
            "reads": len(lengths),
            "bases": total,
            "n50": n50(lengths),
            "mean_length": round(total / len(lengths), 1) if lengths else 0,
        }


# --------------------------------------------------------------------------
# FASTA helpers
# --------------------------------------------------------------------------
def read_fasta(path):
    name, seq = None, []
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = line[1:].strip(), []
            elif line:
                seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)


def write_fasta(path, records, width=60):
    with open(path, "w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), width):
                fh.write(seq[i:i + width] + "\n")


def extract_contig(fasta_file, contig_name, output_file):
    """Lab extract_contig.py logic, but stops with an error if the contig is not found."""
    for header, seq in read_fasta(fasta_file):
        if header == contig_name or header.split()[0] == contig_name:
            write_fasta(output_file, [(header, seq)])
            return len(seq)
    raise PipelineError(f"Contig '{contig_name}' not found in {fasta_file}")


def check_protein_fasta(path):
    path = Path(path)
    if not path.exists():
        raise PipelineError(f"Reference protein file not found: {path}")
    n, letters = 0, ""
    for _, seq in read_fasta(path):
        n += 1
        if len(letters) < 20000:
            letters += seq.upper()
    if n == 0:
        raise PipelineError(f"Reference file {path} contains no FASTA records")
    nuc = sum(letters.count(c) for c in "ACGTUN") / max(len(letters), 1)
    if nuc > 0.9:
        raise PipelineError(
            f"Reference file {path} looks like nucleotide sequence, not protein. "
            f"Proovframe needs a protein FASTA (e.g. a .faa file of a closely related strain)."
        )
    return n


# --------------------------------------------------------------------------
# Commands
# --------------------------------------------------------------------------
def cmd_setup(args):
    report = {}
    for env, spec in ENVS.items():
        present = env in conda_envs()
        missing_tools = []
        if present:
            missing_tools = [t for t in spec["tools"] if not (env_prefix(env) / "bin" / t).exists()]
        if (not present or missing_tools) and not args.check_only:
            exe = conda_exe()
            if not present:
                cmd = [exe, "create", "-y", "-n", env, "-c", "conda-forge", "-c", "bioconda", *spec["packages"]]
            else:
                cmd = [exe, "install", "-y", "-n", env, "-c", "conda-forge", "-c", "bioconda", *spec["packages"]]
            print(f"Installing conda env '{env}' ({', '.join(spec['packages'])}) ...")
            run(cmd, Path(args.log))
            global _ENV_CACHE
            _ENV_CACHE = None
        versions = {}
        for t in spec["tools"]:
            p = conda_envs().get(env, Path("/nonexistent")) / "bin" / t
            if not p.exists():
                versions[t] = "MISSING"
                continue
            vcmd = {"diamond": [str(p), "version"], "seqkit": [str(p), "version"],
                    "proovframe": None}.get(t, [str(p), "--version"])
            if vcmd is None:
                txt = subprocess.run([str(p)], capture_output=True, text=True, env=env_vars(env)).stdout + \
                      subprocess.run([str(p)], capture_output=True, text=True, env=env_vars(env)).stderr
                m = re.search(r"proovframe-v([\d.]+)", txt)
                versions[t] = m.group(1) if m else "installed"
            else:
                r = subprocess.run(vcmd, capture_output=True, text=True)
                versions[t] = (r.stdout or r.stderr).strip().splitlines()[0] if (r.stdout or r.stderr) else "installed"
        report[env] = versions
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    Path(args.output).write_text(json.dumps(report, indent=2))
    for env, v in report.items():
        print(f"  {env:8s} " + ", ".join(f"{k} {val}" for k, val in v.items()))
    if any(val == "MISSING" for v in report.values() for val in v.values()):
        die("Some tools are missing (see above). Run 'setup' without --check-only to install them.")
    print(f"Tool versions written to: {args.output}")


def cmd_samplesheet(args):
    dirs = find_barcode_dirs(args.input_dir)
    out = Path(args.output)
    if out.exists() and not args.force:
        die(f"{out} already exists. Edit it, or use --force to overwrite.")
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["barcode", "sample", "reference"])
        for d in dirs:
            w.writerow([d.name, d.name, ""])
    print(f"Samplesheet template with {len(dirs)} barcodes written to: {out}")
    print("Fill in the 'sample' column (and optionally 'reference' = protein FASTA per sample), then pass it to 'qc'.")


def cmd_qc(args):
    dirs = {d.name: d for d in find_barcode_dirs(args.input_dir)}
    if args.samplesheet:
        sheet = read_samplesheet(args.samplesheet)
        missing = [bc for bc in sheet if bc not in dirs]
        if missing:
            raise PipelineError(f"Barcodes in samplesheet but not in {args.input_dir}: {', '.join(missing)}")
        plan = [(bc, sheet[bc]["sample"], sheet[bc]["reference"]) for bc in sorted(sheet)]
    else:
        plan = [(bc, bc, "") for bc in sorted(dirs)]
    if args.barcodes:
        wanted = {f"barcode{int(b):02d}" if b.isdigit() else b for b in args.barcodes}
        plan = [p for p in plan if p[0] in wanted]
        if not plan:
            raise PipelineError(f"None of --barcodes {args.barcodes} found")

    chopper = tool_path("chopper", "chopper")
    outdir = Path(args.outdir)
    q = args.min_quality
    for bc, sample, ref in plan:
        files = sorted({f for pat in FASTQ_PATTERNS for f in dirs[bc].glob(pat)})
        if not files:
            raise PipelineError(f"No *.fastq.gz files in {dirs[bc]}")
        qc_dir = outdir / sample / "01_qc"
        qc_dir.mkdir(parents=True, exist_ok=True)
        merged = qc_dir / f"{sample}_all.fastq.gz"
        filtered = qc_dir / f"{sample}_qc{q}.fastq.gz"
        log = qc_dir / "qc.log"
        if filtered.exists() and not args.force:
            print(f"[{sample}] {filtered.name} exists, skipping (use --force to redo)")
            continue
        print(f"[{sample}] concatenating {len(files)} files from {bc} ...")
        # Step 1a: cat barcodeXX/*.fastq.gz > all.fastq.gz (gzip members concatenate validly)
        with open(merged, "wb") as out_fh:
            for f in files:
                with open(f, "rb") as in_fh:
                    shutil.copyfileobj(in_fh, out_fh, 16 * 1024 * 1024)
        # Step 1b: gunzip -c all.fastq.gz | chopper -q 12 | gzip > qc12.fastq.gz
        print(f"[{sample}] filtering with chopper -q {q} ...")
        pipe = (
            f"set -o pipefail; gunzip -c '{merged}' | '{chopper}' -q {q} -t {args.threads} "
            f"| gzip > '{filtered}'"
        )
        run(pipe, log, shell=True)
        raw = fastq_stats(merged, args.threads)
        kept = fastq_stats(filtered, args.threads)
        if kept["reads"] == 0:
            raise PipelineError(f"[{sample}] no reads passed chopper -q {q}")
        info = {
            "sample": sample,
            "barcode": bc,
            "input_dir": str(dirs[bc]),
            "n_input_files": len(files),
            "reference": ref,
            "qc": {
                "min_quality": q,
                "merged_fastq": str(merged),
                "filtered_fastq": str(filtered),
                "raw": raw,
                "filtered": kept,
                "percent_reads_kept": round(100 * kept["reads"] / raw["reads"], 1) if raw["reads"] else 0,
                "percent_bases_kept": round(100 * kept["bases"] / raw["bases"], 1) if raw["bases"] else 0,
                "date": now(),
            },
        }
        if args.delete_merged:
            merged.unlink()
            info["qc"]["merged_fastq"] = "(deleted)"
        save_info(outdir, sample, info)
        print(
            f"[{sample}] reads {raw['reads']:,} -> {kept['reads']:,} "
            f"({info['qc']['percent_reads_kept']}%), bases {kept['bases']/1e6:.1f} Mb, N50 {kept['n50']:,}"
        )
    print(f"QC done. Results in: {outdir}")


def parse_assembly_info(path):
    rows = []
    with open(path) as fh:
        header = fh.readline().lstrip("#").strip().split("\t")
        for line in fh:
            if line.strip():
                rows.append(dict(zip(header, line.rstrip("\n").split("\t"))))
    return rows


def cmd_assemble(args):
    flye = tool_path("flye", "flye")
    outdir = Path(args.outdir)
    for sample in select_samples(outdir, args.samples):
        info = load_info(outdir, sample)
        reads = info["qc"]["filtered_fastq"]
        flye_dir = outdir / sample / "02_flye"
        asm = flye_dir / "assembly.fasta"
        if asm.exists() and not args.force:
            print(f"[{sample}] assembly exists, skipping (use --force to redo)")
            continue
        if flye_dir.exists() and args.force:
            shutil.rmtree(flye_dir)
        print(f"[{sample}] Flye --nano-hq --meta ({args.threads} threads) ...")
        cmd = [flye, "--nano-hq", reads, "--meta", "--out-dir", str(flye_dir), "--threads", str(args.threads)]
        run(cmd, outdir / sample / "flye_run.log", env=env_vars("flye"))
        if not asm.exists() or asm.stat().st_size == 0:
            raise PipelineError(f"[{sample}] Flye finished but {asm} is missing or empty")
        contigs = parse_assembly_info(flye_dir / "assembly_info.txt")
        info["assembly"] = {
            "flye_dir": str(flye_dir),
            "assembly_fasta": str(asm),
            "command": " ".join(cmd),
            "n_contigs": len(contigs),
            "total_length": sum(int(c["length"]) for c in contigs),
            "largest_contig": max((int(c["length"]) for c in contigs), default=0),
            "n_circular": sum(c.get("circ.") == "Y" for c in contigs),
            "date": now(),
        }
        save_info(outdir, sample, info)
        a = info["assembly"]
        print(f"[{sample}] {a['n_contigs']} contigs, {a['total_length']/1e6:.2f} Mb, {a['n_circular']} circular")
    print(f"Assembly done. Results in: {outdir}")


def cmd_contigs(args):
    outdir = Path(args.outdir)
    out_rows = []
    for sample in select_samples(outdir, args.samples):
        info = load_info(outdir, sample)
        if "assembly" not in info:
            print(f"[{sample}] not assembled yet, skipping")
            continue
        rows = parse_assembly_info(Path(info["assembly"]["flye_dir"]) / "assembly_info.txt")
        rows.sort(key=lambda r: int(r["length"]), reverse=True)
        for r in rows:
            out_rows.append({
                "sample": sample, "contig": r["seq_name"], "length": int(r["length"]),
                "coverage": int(r["cov."]), "circular": r["circ."], "repeat": r["repeat"],
                "multiplicity": r["mult."],
            })
    if not out_rows:
        die("No assemblies found. Run 'assemble' first.")
    out = Path(args.output) if args.output else outdir / "contigs_overview.tsv"
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(out_rows)
    # short console view: top N contigs per sample
    print(f"{'sample':15s} {'contig':12s} {'length':>10s} {'cov':>6s} circ")
    shown = {}
    for r in out_rows:
        shown[r["sample"]] = shown.get(r["sample"], 0) + 1
        if shown[r["sample"]] <= args.top:
            print(f"{r['sample']:15s} {r['contig']:12s} {r['length']:>10,d} {r['coverage']:>6d} {r['circular']}")
    for s, n in shown.items():
        if n > args.top:
            print(f"{s:15s} ... {n - args.top} more contigs")
    print(f"Full contig table written to: {out}")


def cmd_extract(args):
    outdir = Path(args.outdir)
    pairs = []
    for c in args.contig:
        if "=" not in c:
            die(f"--contig must be CONTIG=LABEL, e.g. contig_1=chromosome (got '{c}')")
        name, label = c.split("=", 1)
        if not SAMPLE_NAME_RE.match(label):
            die(f"Label '{label}' may only contain letters, digits, '.', '_' or '-'")
        pairs.append((name.strip(), label.strip()))
    labels = [lab for _, lab in pairs]
    if len(set(labels)) != len(labels):
        die("Each --contig needs a different label")
    for sample in select_samples(outdir, args.samples):
        info = load_info(outdir, sample)
        if "assembly" not in info:
            raise PipelineError(f"[{sample}] not assembled yet. Run 'assemble' first.")
        asm = info["assembly"]["assembly_fasta"]
        cdir = outdir / sample / "03_contigs"
        cdir.mkdir(parents=True, exist_ok=True)
        contig_rows = {r["seq_name"]: r for r in parse_assembly_info(Path(info["assembly"]["flye_dir"]) / "assembly_info.txt")}
        extracted = {} if args.replace else info.get("extracted", {})
        for name, label in pairs:
            dest = cdir / f"{sample}_{label}.fasta"
            length = extract_contig(asm, name, dest)
            r = contig_rows.get(name, {})
            extracted[label] = {
                "contig": name, "fasta": str(dest), "length": length,
                "coverage": int(r["cov."]) if r else None, "circular": r.get("circ.") if r else None,
            }
            print(f"[{sample}] {name} ({length:,} bp) -> {dest}")
        info["extracted"] = extracted
        save_info(outdir, sample, info)
    print("Extraction done.")


def alignment_coverage(map_tsv, contig_length):
    """Percent of the contig covered by any protein alignment (union of qstart..qend).
    Note: proovframe's own 'Average seq coverage' only counts alignments that contain a
    frameshift, so it is not a measure of how well the reference fits."""
    iv = []
    with open(map_tsv) as fh:
        for line in fh:
            f = line.split("\t")
            if len(f) > 7:
                a, b = int(f[6]), int(f[7])
                iv.append((min(a, b), max(a, b)))
    if not iv or not contig_length:
        return 0.0, 0
    iv.sort()
    covered, (cs, ce) = 0, iv[0]
    for s, e in iv[1:]:
        if s > ce:
            covered += ce - cs + 1
            cs, ce = s, e
        else:
            ce = max(ce, e)
    covered += ce - cs + 1
    return round(100 * covered / contig_length, 1), len(iv)


def parse_proovframe_stats(log_text):
    stats = {}
    for key, pat in (
        ("sites_modified", r"Sites modified:\s+(\d+)"),
        ("internal_stops_masked", r"Internal stops masked:\s+(\d+)"),
        ("percent_seq_in_frameshifted_alignments", r"Average seq coverage:\s+([\d.]+)%"),
    ):
        m = re.findall(pat, log_text)
        if m:
            stats[key] = float(m[-1]) if "." in m[-1] else int(m[-1])
    return stats


def cmd_proovframe(args):
    outdir = Path(args.outdir)
    proov = tool_path("diamond", "proovframe")
    tool_path("diamond", "diamond")
    env = env_vars("diamond")
    for sample in select_samples(outdir, args.samples):
        info = load_info(outdir, sample)
        ref = args.reference or info.get("reference") or ""
        if not ref:
            raise PipelineError(
                f"[{sample}] no protein reference. Give --reference, or fill the 'reference' column in the samplesheet."
            )
        ref = Path(ref).resolve()
        n_prot = check_protein_fasta(ref)
        extracted = info.get("extracted", {})
        if not extracted:
            raise PipelineError(f"[{sample}] no extracted contigs. Run 'extract' first.")
        labels = list(extracted) if args.labels == ["all"] else args.labels
        bad = [lab for lab in labels if lab not in extracted]
        if bad:
            raise PipelineError(f"[{sample}] label(s) {bad} not extracted. Available: {list(extracted)}")
        pdir = outdir / sample / "04_proovframe"
        pdir.mkdir(parents=True, exist_ok=True)
        db = pdir / (re.sub(r"\.(faa|fasta|fa|fas|pep)(\.gz)?$", "", ref.name) + ".dmnd")
        corrections = info.get("proovframe", {})
        for label in labels:
            contig_fa = extracted[label]["fasta"]
            map_tsv = pdir / f"{sample}_{label}_map.tsv"
            fixed = pdir / f"{sample}_{label}_pf.fasta"
            log = pdir / f"{sample}_{label}_proovframe.log"
            if log.exists():
                log.unlink()
            print(f"[{sample}] proovframe map {label} vs {ref.name} ({n_prot:,} proteins) ...")
            map_cmd = [proov, "map", "-a", str(ref), "-d", str(db), "-o", str(map_tsv),
                       "-t", str(args.threads), "-m", args.diamond_mode, contig_fa]
            run(map_cmd, log, env=env)
            if not map_tsv.exists():
                raise PipelineError(f"[{sample}] proovframe map produced no {map_tsv}")
            n_aln = sum(1 for _ in open(map_tsv))
            print(f"[{sample}] proovframe fix {label} ({n_aln:,} protein alignments) ...")
            fix_cmd = [proov, "fix", "-o", str(fixed), contig_fa, str(map_tsv)]
            run(fix_cmd, log, env=env)
            stats = parse_proovframe_stats(Path(log).read_text())
            corr_len = sum(len(s) for _, s in read_fasta(fixed))
            aln_cov, _ = alignment_coverage(map_tsv, extracted[label]["length"])
            corrections[label] = {
                "reference": str(ref), "n_reference_proteins": n_prot, "map_tsv": str(map_tsv),
                "corrected_fasta": str(fixed), "n_alignments": n_aln, "length_before": extracted[label]["length"],
                "length_after": corr_len, "percent_contig_covered_by_protein_alignments": aln_cov,
                **stats, "date": now(),
            }
            warn = "  <- low: reference may be too distant" if aln_cov < 30 and extracted[label]["length"] > 100000 else ""
            print(f"[{sample}] {label}: {stats.get('sites_modified', '?')} sites modified, "
                  f"{aln_cov}% of contig covered by protein alignments{warn} -> {fixed}")
        info["proovframe"] = corrections
        save_info(outdir, sample, info)
    print("Proovframe done.")


def cmd_summary(args):
    outdir = Path(args.outdir)
    upload = outdir / "final_assemblies"
    upload.mkdir(parents=True, exist_ok=True)
    rows = []
    for sample in select_samples(outdir, args.samples):
        info = load_info(outdir, sample)
        qc = info.get("qc", {})
        a = info.get("assembly", {})
        ext = info.get("extracted", {})
        pf = info.get("proovframe", {})
        row = {
            "sample": sample,
            "barcode": info.get("barcode"),
            "input_files": info.get("n_input_files"),
            "raw_reads": qc.get("raw", {}).get("reads"),
            "raw_Mb": round(qc.get("raw", {}).get("bases", 0) / 1e6, 2) if qc else None,
            "raw_N50": qc.get("raw", {}).get("n50"),
            "min_quality": qc.get("min_quality"),
            "qc_reads": qc.get("filtered", {}).get("reads"),
            "qc_Mb": round(qc.get("filtered", {}).get("bases", 0) / 1e6, 2) if qc else None,
            "qc_N50": qc.get("filtered", {}).get("n50"),
            "qc_mean_length": qc.get("filtered", {}).get("mean_length"),
            "pct_reads_kept": qc.get("percent_reads_kept"),
            "pct_bases_kept": qc.get("percent_bases_kept"),
            "assembly_contigs": a.get("n_contigs"),
            "assembly_Mb": round(a["total_length"] / 1e6, 3) if a else None,
            "largest_contig": a.get("largest_contig"),
            "circular_contigs": a.get("n_circular"),
            "est_depth_x": round(qc["filtered"]["bases"] / a["total_length"], 1) if a and qc else None,
        }
        final_records = []
        for label, e in ext.items():
            p = pf.get(label)
            row[f"{label}_contig"] = e["contig"]
            row[f"{label}_length"] = e["length"]
            row[f"{label}_coverage"] = e["coverage"]
            row[f"{label}_circular"] = e["circular"]
            row[f"{label}_proovframe_sites"] = p.get("sites_modified") if p else "not corrected"
            row[f"{label}_protein_aln_cov_pct"] = p.get("percent_contig_covered_by_protein_alignments") if p else None
            src = p["corrected_fasta"] if p else e["fasta"]
            tag = "pf" if p else "raw"
            dest = upload / f"{sample}_{label}_{tag}.fasta"
            shutil.copyfile(src, dest)
            final_records += [(f"{sample}_{label} {h}", s) for h, s in read_fasta(src)]
        if final_records:
            genome = upload / f"{sample}_genome.fasta"
            write_fasta(genome, final_records)
            row["final_genome_fasta"] = str(genome)
        refs = {p["reference"] for p in pf.values()}
        row["protein_reference"] = ";".join(sorted(Path(r).name for r in refs)) if refs else None
        rows.append(row)
    # union of columns, stable order
    cols = []
    for r in rows:
        for k in r:
            if k not in cols:
                cols.append(k)
    out = Path(args.output) if args.output else outdir / "wgs_summary.csv"
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow({c: ("" if r.get(c) is None else r.get(c)) for c in cols})
    print(f"Summary of {len(rows)} sample(s) written to: {out}")
    print(f"Files for CheckM (Galaxy) and Proksee/Bakta are in: {upload}")


# --------------------------------------------------------------------------
def build_parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="command", required=True)

    s = sub.add_parser("setup", help="Create/check the chopper, flye and diamond conda environments")
    s.add_argument("--check-only", action="store_true", help="Only report versions, do not install")
    s.add_argument("--output", default="tmp/wgs_tool_versions.json")
    s.add_argument("--log", default="tmp/wgs_setup.log")
    s.set_defaults(func=cmd_setup)

    s = sub.add_parser("samplesheet", help="Write a barcode,sample,reference template CSV")
    s.add_argument("--input-dir", required=True, help="Folder containing barcode01/, barcode02/, ... (fastq_pass)")
    s.add_argument("--output", required=True)
    s.add_argument("--force", action="store_true")
    s.set_defaults(func=cmd_samplesheet)

    s = sub.add_parser("qc", help="Concatenate reads per barcode and filter with chopper")
    s.add_argument("--input-dir", required=True, help="Folder containing barcode01/, barcode02/, ... (fastq_pass)")
    s.add_argument("--outdir", required=True)
    s.add_argument("--samplesheet", help="CSV barcode,sample[,reference]; renames barcodes to sample names")
    s.add_argument("--barcodes", nargs="+", help="Only these barcodes (e.g. barcode03 or 3)")
    s.add_argument("--min-quality", type=int, required=True, help="chopper -q (lab protocol: 12)")
    s.add_argument("--threads", type=int, required=True)
    s.add_argument("--delete-merged", action="store_true", help="Delete the concatenated raw file after filtering")
    s.add_argument("--force", action="store_true")
    s.set_defaults(func=cmd_qc)

    s = sub.add_parser("assemble", help="Flye --nano-hq --meta on filtered reads")
    s.add_argument("--outdir", required=True)
    s.add_argument("--samples", nargs="+", help="Sample names (default: all)")
    s.add_argument("--threads", type=int, required=True)
    s.add_argument("--force", action="store_true")
    s.set_defaults(func=cmd_assemble)

    s = sub.add_parser("contigs", help="Table of Flye contigs (length, coverage, circular) for choosing what to extract")
    s.add_argument("--outdir", required=True)
    s.add_argument("--samples", nargs="+")
    s.add_argument("--top", type=int, default=8, help="Contigs per sample to print (all go to the file)")
    s.add_argument("--output")
    s.set_defaults(func=cmd_contigs)

    s = sub.add_parser("extract", help="Extract chosen contigs, e.g. --contig contig_1=chromosome --contig contig_2=plasmid")
    s.add_argument("--outdir", required=True)
    s.add_argument("--samples", nargs="+", required=True, help="Sample names, or 'all' to use the same contigs everywhere")
    s.add_argument("--contig", action="append", required=True, help="CONTIG=LABEL (repeatable)")
    s.add_argument("--replace", action="store_true", help="Forget previously extracted contigs for these samples")
    s.set_defaults(func=cmd_extract)

    s = sub.add_parser("proovframe", help="Frameshift correction: proovframe map + fix against a protein reference")
    s.add_argument("--outdir", required=True)
    s.add_argument("--samples", nargs="+", required=True, help="Sample names or 'all'")
    s.add_argument("--reference", help="Protein FASTA (.faa). Overrides the samplesheet 'reference' column")
    s.add_argument("--labels", nargs="+", required=True,
                   help="Which extracted contigs to correct, e.g. chromosome, or 'all'")
    s.add_argument("--threads", type=int, required=True)
    s.add_argument("--diamond-mode", default="more-sensitive",
                   choices=["fast", "sensitive", "mid-sensitive", "more-sensitive", "very-sensitive", "ultra-sensitive"])
    s.set_defaults(func=cmd_proovframe)

    s = sub.add_parser("summary", help="One table for all samples + final FASTA files for CheckM/Proksee")
    s.add_argument("--outdir", required=True)
    s.add_argument("--samples", nargs="+")
    s.add_argument("--output", help="Default: <outdir>/wgs_summary.csv")
    s.set_defaults(func=cmd_summary)
    return p


def main():
    sys.stdout.reconfigure(line_buffering=True)  # progress visible when run in background
    args = build_parser().parse_args()
    try:
        args.func(args)
    except PipelineError as e:
        die(str(e))
    except subprocess.CalledProcessError as e:
        die(f"{e}")


if __name__ == "__main__":
    main()
