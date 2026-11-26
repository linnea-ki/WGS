---
name: wgs-nanopore-assembly
description: >-
  Assemble bacterial isolate genomes from barcoded Oxford Nanopore WGS runs
  (MinKNOW fastq_pass/barcodeNN folders). Concatenates reads per barcode,
  filters with chopper (-q 12), assembles with Flye (--nano-hq --meta), extracts
  chosen contigs (e.g. contig_1 chromosome, contig_2 plasmid), corrects
  frameshifts with Proovframe against a user-uploaded reference protein FASTA,
  and writes one summary table for all samples plus final FASTA files ready for
  CheckM (Galaxy France) and Bakta (Proksee). Supports renaming barcodes to
  sample names via a samplesheet. Use for "assemble my nanopore barcodes",
  "run the WGS pipeline", "chopper/Flye/proovframe" requests.
---

# Nanopore WGS assembly (barcode → corrected genome)

## Overview

Lab protocol for isolate genomes (gut and vaginal isolates, e.g. *Lactobacillus*)
sequenced on Nanopore with barcoding. One helper script runs every step, per
sample, from its own conda environment (`chopper`, `flye`, `diamond`). No
manual `conda activate` is needed. All results go to files under `--outdir`.

| Step | Command | Tool / settings (lab protocol) |
|---|---|---|
| 0 | `setup` | create/check conda envs `chopper` (chopper, seqkit), `flye`, `diamond` (diamond, proovframe) |
| 0 | `samplesheet` | template CSV `barcode,sample,reference` for renaming barcodes |
| 1 | `qc` | `cat barcodeNN/*.fastq.gz` → `gunzip -c \| chopper -q 12 \| gzip` |
| 2 | `assemble` | `flye --nano-hq <qc12.fastq.gz> --meta --out-dir …` |
| 2 | `contigs` | show Flye `assembly_info.txt` (length, coverage, circular) |
| 2 | `extract` | extract chosen contigs (lab `extract_contig.py` logic) |
| 3 | `proovframe` | `proovframe map -a <ref.faa>` → `proovframe fix` |
| → | `summary` | one CSV for all samples + `final_assemblies/` for CheckM and Proksee |

Steps 4–5 (CheckM on Galaxy France, Bakta on Proksee) are manual web steps:
see `references/checkm_proksee.md`.

## Dependencies

- Conda/mamba on PATH. Environments are created by `setup` (see
  `references/environment_setup.md`). They live outside the project folder and
  may need recreating in a new session: always run `setup --check-only` first.
- `bakta-genome-annotation` skill: **optional** local alternative to Proksee
  for annotation. Use only if the user asks for local annotation.
- `ncbi-sequence-fetch` skill: only if the user explicitly asks the agent to
  download a reference proteome instead of uploading one.

## Quick Start

```bash
S=skills/wgs-nanopore-assembly/scripts/wgs_pipeline.py
python $S setup --check-only            # installs nothing; run without the flag if anything is MISSING
python $S samplesheet --input-dir data/run1/fastq_pass --output data/run1/samples.csv
# user edits samples.csv: barcode01 -> Lj03, ...
python $S qc --input-dir data/run1/fastq_pass --outdir results/wgs_run1 \
    --samplesheet data/run1/samples.csv --min-quality 12 --threads 16
python $S assemble  --outdir results/wgs_run1 --threads 16
python $S contigs   --outdir results/wgs_run1
python $S extract   --outdir results/wgs_run1 --samples Lj03 --contig contig_1=chromosome --contig contig_2=plasmid
python $S proovframe --outdir results/wgs_run1 --samples Lj03 --reference refs/L_jensenii.faa --labels chromosome --threads 16
python $S summary   --outdir results/wgs_run1
```

## Workflow (agent instructions)

Run the steps in order. Use `nproc` to choose `--threads` (leave 2 cores free).
Use the `ki` Python (`python`); the script needs only the standard library.

### 0. Inputs and sample names
- Ask where the run is. Expected layout: `<run>/fastq_pass/barcode01/*.fastq.gz`,
  `barcode02/…`. `unclassified/` is ignored. Suggest uploading to `data/<run>/`.
- **Ask whether the user wants to rename barcodes to sample names.** If yes, run
  `samplesheet`, then let them fill in the `sample` column (they can edit the
  CSV in the file panel, or tell you the mapping and you write it). Only
  barcodes listed in the samplesheet are processed. Barcodes may be written
  `barcode03`, `03` or `3`. Sample names: letters, digits, `.`, `_`, `-`.
- Optional `reference` column: one protein FASTA per sample (path relative to
  the samplesheet). Useful when barcodes are different species.

### 1. QC (`qc`)
- `--min-quality 12` is the lab standard. Only change it if the user asks.
- Creates `<sample>/01_qc/<sample>_all.fastq.gz` (concatenated) and
  `<sample>_qc12.fastq.gz` (filtered, gzipped). Flye reads the gzipped file
  directly, so no separate gunzip step is needed.
- `--delete-merged` removes the concatenated raw file afterwards to save
  space. Ask before using it.
- Report reads/bases kept per sample. Flag any sample with < 20× estimated
  depth (filtered bases / expected genome size) as likely to assemble poorly.

### 2. Assembly and contig choice (`assemble`, `contigs`, `extract`)
- `assemble` runs Flye `--nano-hq --meta` (lab setting; `--meta` copes with
  uneven coverage such as high-copy plasmids). It takes minutes per sample,
  so run it in the background for many samples.
- Run `contigs` and **show the user the table** (contig, length, coverage,
  circular). Then **ask which contigs to keep** and what to call them. Default
  suggestion: `contig_1=chromosome` (usually the largest) and `contig_2=plasmid`.
  Check the table, though: Flye numbering is not sorted by length, so name the
  contigs that actually are the largest circular / plasmid-sized ones.
- Contig choice can differ per sample: call `extract` once per sample.
  `--samples all` applies the same contigs to every sample.
- The user does not rerun assemblies. Do not rerun Flye unless asked.

### 3. Frameshift correction (`proovframe`)
- **STOP and ask the user to upload the reference protein FASTA** (`.faa`,
  proteins of a closely related strain/species, e.g. from NCBI RefSeq) unless
  the samplesheet already has a `reference` for that sample. Do not pick or
  download a reference yourself unless the user explicitly asks.
- Ask which extracted contigs to correct. Lab default: `--labels chromosome`.
  `--labels all` also corrects the plasmid. That is only useful if the
  reference contains plasmid proteins; otherwise few sites change.
- Proovframe only changes sites supported by a protein alignment. Report
  "sites modified" and "% of contig covered by protein alignments" per contig
  (calculated by the script from `map.tsv`). In the test with a same-species
  *L. jensenii* reference this was ~60 %. Below ~30 % on a chromosome, the
  reference is probably too distant: suggest a closer one. Ignore Proovframe's own
  "Average seq coverage" line. It counts only alignments that contain a frameshift.
- Deletions that Proovframe fills are inserted as lowercase `n` in the corrected
  FASTA. This is expected and is how you spot corrected sites.
- Outputs: `<sample>/04_proovframe/<sample>_<label>_map.tsv` and
  `<sample>_<label>_pf.fasta`.

### 4. Summary (`summary`)
- Writes `<outdir>/wgs_summary.csv`: **one row per sample** with read QC,
  assembly stats, each extracted contig (length, coverage, circular,
  Proovframe sites) and the reference used.
- Copies final files to `<outdir>/final_assemblies/`:
  `<sample>_<label>_pf.fasta` (corrected) or `<sample>_<label>_raw.fasta`
  (not corrected), plus `<sample>_genome.fasta` (all kept contigs in one file).
- Point the user to `references/checkm_proksee.md` for CheckM (Galaxy France)
  and Bakta (Proksee).

## Error handling

The script stops (exit code 1, `ERROR:` message) instead of continuing when:
- a conda env/tool is missing → run `setup` (without `--check-only`);
- a barcode folder has no `*.fastq.gz`, or a samplesheet barcode is absent;
- no reads pass chopper, or Flye produces no assembly;
- a requested contig name is not in `assembly.fasta` (the original
  `extract_contig.py` silently wrote an empty file);
- the reference file is missing, empty, or is nucleotide rather than protein.

On failure, show the user the error and the log path it names (`qc.log`,
`flye_run.log`, `*_proovframe.log`). Do not work around it silently.
Existing outputs are skipped on re-run. Use `--force` to redo `qc`/`assemble`.

## Output layout

```
<outdir>/
├── wgs_summary.csv              # one row per sample
├── contigs_overview.tsv         # all Flye contigs, all samples
├── final_assemblies/            # upload these to Galaxy / Proksee
└── <sample>/
    ├── sample_info.json         # everything the summary uses
    ├── 01_qc/   <sample>_all.fastq.gz, <sample>_qc12.fastq.gz, qc.log
    ├── 02_flye/ assembly.fasta, assembly_info.txt, flye.log, ...
    ├── 03_contigs/ <sample>_chromosome.fasta, <sample>_plasmid.fasta
    └── 04_proovframe/ <sample>_chromosome_map.tsv, <sample>_chromosome_pf.fasta, log
```

## Common Mistakes

- **Wildcard:** concatenate with `*.fastq.gz`. A bare `fastq.gz` (as in the old
  protocol) matches nothing. The script handles this.
- **Folder name case:** the old protocol wrote the map to `proovframe/` but read
  it from `Proovframe/`. Linux treats these as different folders. The script
  uses one fixed folder per sample.
- **Wrong reference type:** Proovframe needs *protein* FASTA (`.faa`), not a
  genome `.fna`. A distant reference gives low alignment coverage and few corrections.
- **Assuming contig_1 is the chromosome:** check length and circularity in
  `contigs` before extracting.
- **Uploading one contig to CheckM when the chromosome is fragmented:** if the
  chromosome is not a single circular contig, extract all chromosomal contigs and
  upload `<sample>_genome.fasta`. Otherwise CheckM underestimates completeness.
