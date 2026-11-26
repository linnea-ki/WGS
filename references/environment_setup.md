# Conda environments (lab protocol)

The workflow uses three separate environments, so tool dependencies do not clash.
`wgs_pipeline.py setup` creates them automatically. The equivalent manual commands are:

```bash
# QC
conda create -n chopper -c conda-forge -c bioconda chopper seqkit
# Assembly
conda create -n flye -c conda-forge -c bioconda flye
# Frameshift correction
conda create -n diamond -c conda-forge -c bioconda diamond proovframe
```

`seqkit` is an addition to the original protocol. It is used only to count reads,
bases and N50 for the summary table.

The script calls each tool from its environment's `bin/` folder, so you do not
need `conda activate` when using the script. To run commands by hand, activate
the matching environment first (`conda activate chopper|flye|diamond`).

Versions tested with this skill (November 2026): chopper 0.15.0, seqkit 2.14.0,
Flye 2.9.7, DIAMOND 2.2.9, Proovframe 0.9.7.

## Original manual commands (for reference)

```bash
cat barcode03/*.fastq.gz > bc03all.fastq.gz
gunzip -c bc03all.fastq.gz | chopper -q 12 | gzip > bc03qc12.fastq.gz
flye --nano-hq bc03qc12.fastq.gz --meta --out-dir fbc03qc12
python extract_contig.py fbc03qc12/assembly.fasta contig_1 assembly1c.fasta
python extract_contig.py fbc03qc12/assembly.fasta contig_2 assembly1p.fasta
mkdir -p proovframe
proovframe map -a /path/to/Reference_Species.faa -o proovframe/ass_Lj03_12map.tsv assembly1c.fasta
proovframe fix -o proovframe/ass_pfLj03_12.fasta assembly1c.fasta proovframe/ass_Lj03_12map.tsv
```
