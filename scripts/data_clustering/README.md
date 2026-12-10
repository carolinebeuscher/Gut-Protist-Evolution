# Data clustering: building the grouping key

Builds `grouping_key.tsv`, which links each sample ID to its taxonomy,
host association (HA or FL) and aerotolerance. Almost every stats and plot
step uses it to split samples into lineages and compare groups.

## Run order

These rules only run when `provided_grouping_key` in config is empty. If it
points to a file, that file is used and both rules are skipped.

| # | Snakemake rule | Script | What it does | Output |
|---|---|---|---|---|
| 1 | `get_taxonomy` | `ncbi_taxonomy.py` | Looks up each species in `species_list` in NCBI Taxonomy and writes its lineage (genus up to clade). | `taxonomy_raw.tsv` |
| 2 | `add_clustering` | `add_clustering.py` | Adds `host_association` (HA/FL), `aerotolerance` (aerobic/anaerobic) and `sample_id` (matched from `sample_key`) to the raw taxonomy. | `grouping_key.tsv` |

## Notes

- If you edit `grouping_key.tsv` by hand (e.g. to add species), keep the
  14 tab-separated columns. Every downstream stats table and plot depends on
  it, so rerun them afterwards.
