# Snakemake pipeline

Compares the proteomes of host-associated (HA) and free-living (FL) protists
within several eukaryotic lineages. Starting from genomes (`.fna`) and/or
proteomes (`.faa`), it predicts and filters proteins, annotates them (KEGG,
InterPro, CAZymes), groups them into orthogroups, scores horizontal gene
transfer, and tests HA vs FL within each lineage.

This is an ongoing project, not the finished pipeline.

## What's here

| Folder / file | What it is |
|---|---|
| `Snakefile.smk` | The pipeline: every rule, in run order. |
| `config/config.yaml` | All paths and settings. |
| `profiles/slurm/` | Snakemake profile that sends each rule to SLURM as its own job. |
| `envs/` | Conda environments the rules use. |
| `scripts/` | Scripts the rules call, one folder per tool, each with a README. |
| `input_files/` | Reference tables, sample lists and gene coordinates (README inside). |
| `fastas/` | Input genomes (`fna/`) and proteomes (`faa_*/`). |
| `busco_downloads/` | BUSCO lineage datasets, downloaded by BUSCO on first use. |
| `outdir_nocil/` | Outputs of the run without the rumen ciliates. |
| `outdir_cil/` | Outputs of the run with the rumen ciliates. |
| `sept_outdir/` | Outputs of the first run (September 2026). |
| `sept_settings/` | The config and scripts that produced `sept_outdir/`. Kept so that run can be traced; not used now. |

## Requirements

- Snakemake, with the SLURM profile in `profiles/slurm/`
- Conda (environments in `envs/` are built on first run)
- Apptainer/Singularity, for the BRAKER, MetaEuk, BUSCO, KofamScan and dbCAN
  containers set in config

## Running

1. **Edit `config/config.yaml`.**
   - `root` and `project` at the top: every other path is built from them,
     so these are the only paths to change when switching user.
   - `protein_dir`, `outdir`, `filtered_faa_dir` and the `input_files/`
     sample files: pick the `nocil` or `cil` versions.
   - `existing_outputs`: point at earlier results to reuse them instead of
     rerunning slow tools (BRAKER, BUSCO, InterProScan, ...).
   - Settings for each tool are grouped under its name; the comments say
     what each one does.
2. **Dry run** to check what will run:
   ```bash
   snakemake -s Snakefile.smk --profile profiles/slurm -n
   ```
3. **Submit** from the project folder (one level up):
   ```bash
   sbatch run_snakemake.sh
   ```
   This submits the Snakemake head job, which sends each rule to SLURM as a
   separate job. Before the first run, set `--account`, `--mail-user`,
   `--time`, `--conda-prefix` and the `cd` path in `run_snakemake.sh`.
4. **Check logs.** The head job writes to
   `../logs/snakemake_head_<JOBID>.log`. Each rule writes its own log under
   the output folder. An interrupted run picks up where it stopped
   (`--rerun-incomplete` is already in `run_snakemake.sh`).

## Pipeline order

| Step | Scripts folder | What it does |
|---|---|---|
| 1 | `gene_prediction/` | Predicts proteins for genome-only samples (BRAKER, MetaEuk if that fails). |
| 2 | `data_cleaning/` | Drops low-completeness proteomes (BUSCO) and sequences under 50 aa. |
| 3 | `data_clustering/` | Builds `grouping_key.tsv` (taxonomy, HA/FL, aerobic/anaerobic), unless one is provided. |
| 4 | `gene_annotation/kofam/` | KEGG pathway and module completeness. |
| 4 | `gene_annotation/interproscan/` | Protein domains. |
| 4 | `gene_annotation/dbcan/` | Carbohydrate-active enzymes. |
| 5 | `comp_genomics/orthofinder/` | Orthogroups. |
| 5 | `comp_genomics/alien/` | Alien index (HGT candidates) and contig contamination QC. |

Steps with the same number run in parallel. Each tool ends with its stats
(HA vs FL within each lineage) and plots. The main PDFs are also copied
into `<outdir>/plots/`. See each folder's README for its rules and outputs.

## Adding genomes

1. Put genomes in `fastas/fna/` or proteomes in the `fastas/faa_*/` folder
   the config uses. File names must be the sample ID (e.g. `Darum.faa`).
2. Add the species to the `input_files/` sample files (species list,
   sample key, HA and aerobic lists) and to the grouping key.
3. For a proteome-only sample, add its gene coordinates to
   `input_files/coordinates/` (see that README), or it is left out of the
   steps that need them.

For the rumen ciliates there is a script that does all of this:
`../run_once_b4_sm/add_rumen_ciliates/`.

