# Steps 4–5: CheckM (Galaxy France) and Bakta (Proksee)

These are manual web steps. Upload files from `<outdir>/final_assemblies/`:

| File | Use |
|---|---|
| `<sample>_chromosome_pf.fasta` | frameshift-corrected chromosome (lab default upload) |
| `<sample>_genome.fasta` | all kept contigs (chromosome + plasmid) in one file |
| `<sample>_<label>_raw.fasta` | a contig that was not Proovframe-corrected |

## Step 4: Genome completeness, CheckM v1.2.5 on Galaxy France

1. Go to https://usegalaxy.fr and log in.
2. Upload the corrected assembly (e.g. `Lj03_chromosome_pf.fasta`). Set the type to `fasta`.
3. Search the tool panel for **CheckM** and choose the lineage workflow (`lineage_wf`).
4. Select the uploaded assembly as input and run.
5. Record **completeness** and **contamination**. Common thresholds for a
   high-quality isolate genome are > 95 % complete and < 5 % contaminated.
   You can add them as extra columns to `wgs_summary.csv`.

CheckM v1.2.5 can also be installed locally with conda, but the lab protocol
uses Galaxy.

## Step 5: Annotation, Bakta v1.8.2 (db v5.0 light) on Proksee

1. Go to https://proksee.ca and start a new project. Upload the corrected
   assembly, or `<sample>_genome.fasta` to show the plasmid in the same map.
2. Open the **Bakta** tool from the tool menu and run it.
3. View the circular genome map and export the annotation (GenBank / EMBL / GFF3).

A local alternative is the `bakta-genome-annotation` skill. Use it only if the
user asks for annotation inside Codon.
