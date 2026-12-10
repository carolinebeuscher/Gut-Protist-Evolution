# dbCAN: CAZyme annotation

Annotates carbohydrate-active enzyme (CAZyme) families in each proteome, then
tests which families differ between host-associated (HA) and free-living (FL)
species within each lineage.

Runs on the BUSCO-filtered, length-filtered proteomes (see `data_cleaning/`)
and needs `grouping_key.tsv` (see `data_clustering/`).

## Run order

| # | Snakemake rule | Script | What it does | Output |
|---|---|---|---|---|
| 1 | `run_dbcan` | `dbcan.sh` | Runs run_dbcan (in the `dbcan_sif` container) on one proteome: CAZyme families from HMMER, dbCAN_sub and DIAMOND, plus CAZyme gene clusters and substrate predictions. One job per sample. | `{sample}_overview.txt` |
| 2 | `clean_dbcan` | `clean_dbcan.py` | Collapses the three tools' predictions into one family per gene. Multi-domain genes get every family any tool found, joined with `+` in the order the tools report them. Single-domain genes where the tools disagree on the major family are printed as `ERROR: Disagreement` and dropped. One job per sample. | `{sample}_dbcan_summary.txt` |
| 3 | `summarize_dbcan` | `combine_dbcan.py` | Combines all samples' summaries into one table (one row per species x family, with gene counts, `pct_genes` and `pct_occurrences`) and adds the taxonomy and lifestyle columns from `grouping_key.tsv`. Runs once. | `dbcan_combined.tsv` |
| 4 | `dbcan_stats` | `dbcan_stats.py` | Within one lineage (`dbcan_groups` in config), compares each family between the two labels of `dbcan_compare_col` (default HA vs FL) with Mann-Whitney U on `dbcan_metric` (default `pct_genes`) and Benjamini-Hochberg correction. `log2fc = log2((mean_HA + 0.01) / (mean_FL + 0.01))`, so positive means higher in HA. One job per lineage. | `{group}_dbcan_stats.tsv` |
| 5 | `merge_dbcan_stats` | `all_dbcan_stats.py` | Puts every lineage's results side by side in one wide table. `dbcan_cazyme_list` can limit it to chosen families. Runs once. | `all_lineages_dbcan_stats.tsv` |
| 6 | `plot_dbcan` | `plot_dbcan_ha_enriched.R` | Dot matrix of HA-enriched families, CAZy class x lineage. A family counts if it is BH-significant with `log2fc > 0`, or found only in HA species (in at least `dbcan_plot_min_n_ha`). Filled dot = at least one significant family; hollow = HA-only. Reads the step 4 tables. | `plots/dbcan_ha_enriched.{pdf,png,tsv}` |

## Notes

- Each family is put in the CAZy class of its first module, so `GH13+CBM48`
  counts as GH. Changing the module order changes the plot.
- Config keys: `dbcan_groups`, `dbcan_compare_col`, `dbcan_metric`,
  `dbcan_cazyme_list`, `dbcan_plot_min_n_ha`.
