# Add rumen ciliates: adding the Xie et al. 2026 genomes

Adds the rumen ciliate genomes (RCG_450) from Xie et al. 2026 to the project
so the main Snakemake pipeline can use them. It downloads the genomes, keeps
one representative genome per species, gives each a sample ID, adds them to
`sample_key.tsv` and `grouping_key.tsv`, and copies their proteomes and gene
coordinates into the Snakemake folders.

Snakemake does not run this. Run it once, by hand, before the main pipeline.

## Setup

```bash
conda env create -f add_rumen_ciliates.yaml
conda activate add_rumen_ciliates
```

Before running, put these in the input folder (`$BASE/input`):

- `sample_key.tsv` and `grouping_key.tsv`: the current project keys.
  On first use, the script saves untouched copies as `og_sample_key.tsv` and
  `og_grouping_key.tsv`. Every rerun rebuilds from those copies, so rerunning
  never adds the new genomes twice.
- `HA.txt` and `aerobic.txt`: species lists used to set `host_association`
  and `aerotolerance` for the new genomes.

The Python scripts are read from `SCRIPT_DIR` (default `$BASE/scripts`), so
copy this folder's `.py` files there, or set `SCRIPT_DIR` to this folder.

## Usage

```bash
bash add_rumen_ciliates.sh                    # every step, in order
bash add_rumen_ciliates.sh filter copy_faa    # only these steps, in the order given
```

The paths at the top of the script can be overridden with environment
variables, e.g. `BASE=/path/to/dir bash add_rumen_ciliates.sh`. The main ones
are `BASE` (working folder), `SNAKE_DIR` (Snakemake project), `PRO_DIR`
(where the proteomes go) and `GTF_DIR` (where the gene coordinates go).

## Steps

Each step is a function in `add_rumen_ciliates.sh`. In order:

| # | Step | Script | What it does | Output |
|---|---|---|---|---|
| 1 | `download` | (curl/wget) | Downloads every file in figshare article 27229761 (includes `RCG_450.pep.zip` and `RCG_450.gtf.zip`). | `ciliates_download/` |
| 2 | `summary` | (curl) | Downloads the genome summary sheet from CNCB. Skipped if it already exists. | `input/RCG_450_summary.xlsx` |
| 3 | `unzip` | (unzip) | Unzips the proteomes. Skipped if the folder already exists. | `ciliates_download/RCG_450.pep/` |
| 4 | `rename_faa` | (inside the script) | Renames `*.ok.pep` to `*.faa` and replaces `_` with `-` in the file names. | renamed files in `RCG_450.pep/` |
| 5 | `gtf` | (unzip) | Copies `RCG_450.gtf.zip` into `GTF_RAW_DIR` and unzips it there. | `.gtf` files in `GTF_RAW_DIR` |
| 6 | `filter` | `filter_genomes.py` | Keeps only rows marked "Yes" in the sheet's "Representative genome for each species" column. Stops if any species has more than one "Yes" row. | `input/rep_RCG_450_summary.xlsx` |
| 7 | `sample_ids` | `generate_sample_ids.py` | Makes a short sample ID for each representative genome, following the project's naming: first 2 letters of the genus + first 3 of the species (`Dasytricha ruminantium` -> `Darum`), or genus + tag for "sp." names (`Dasytricha sp. RCG4` -> `DaRCG4`). Clashes with existing IDs get `-1`, `-2` or `x` suffixes. | `input/sample_species_key.tsv` (sample_id, species), `input/genomename_sampleid_key.tsv` (original name, sample_id) |
| 8 | `sample_key` | (cat) | Rebuilds `sample_key.tsv` as the original plus the new rows. | `input/sample_key.tsv` |
| 9 | `rename_xlsx` | `rename_xlsx_genomes.py` | Replaces the sheet's "Genome name" column with the new sample IDs. Stops if any genome is missing from the rename map. | `input/new_RCG_450_summary.xlsx` |
| 10 | `taxonomy` | `parse_genome_xlsx.py` | Splits each genome's GTDB taxonomy string into the grouping key's rank columns (species to domain) and converts the assembly type to `genome_type` (monoculture, MAG or SAG). `clade_1`-`clade_3` are left as NA. | `input/new_groupings.tsv` |
| 11 | `grouping_key` | `combine_taxonomy.py` | Combines the original grouping key with the new rows, setting `host_association` and `aerotolerance` from `HA.txt` and `aerobic.txt`. If a species is already in the original key, the original row is kept and the new genome is dropped. Original rows get `genome_type = monoculture`. | `input/grouping_key.tsv` |
| 12 | `species` | (cut) | Writes column 2 (species) of the new grouping key, without the header. | `input/species.txt` |
| 13 | `copy_faa` | `rename_faa.py` | Copies each representative genome's `.faa` into `PRO_DIR` as `{sample_id}.faa`, trying the original name and then with `_` replaced by `-`. Any it can't find are reported. | `PRO_DIR/{sample_id}.faa` |
| 14 | `drop_dupes` | (inside the script) | Deletes copied `.faa` files for new genomes that step 11 dropped (species already in the key). Never touches other files in `PRO_DIR`. | |
| 15 | `copy_gtf` | (inside the script) | Copies the `.gtf` of every new genome kept in the grouping key to `GTF_DIR` as `{sample_id}.gtf`, trying `_` and `-` versions of the name. Missing ones are reported as warnings. | `GTF_DIR/{sample_id}.gtf` |

## After running

Point the main pipeline's config at the outputs: `sample_key`,
`species_list` and the grouping key, `PRO_DIR` for the proteomes, and
`GTF_DIR` (`gtf_dir`) for the coordinates used by `comp_genomics/alien/`.

## Notes

- `clade_1`-`clade_3` are NA for every new genome. Fill them in by hand if a
  stats step groups lineages on those columns (e.g. `dbcan_groups` with
  `col: "clade_1"`), or the new ciliates won't be in any of those lineages.
- Species with no "Yes" representative row in the summary sheet are silently
  left out at step 6.
- Each script's header describes its inputs, outputs and usage in more detail.
