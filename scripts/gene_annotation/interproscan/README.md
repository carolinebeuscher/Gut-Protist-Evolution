# InterProScan: protein domain annotation

Annotates protein domains in each proteome, then tests which InterPro domains
differ between host-associated (HA) and free-living (FL) species within each
lineage.

Runs on the BUSCO-filtered, length-filtered proteomes (see `data_cleaning/`)
and needs `grouping_key.tsv` (see `data_clustering/`).

## Run order

| # | Snakemake rule | Script | What it does | Output |
|---|---|---|---|---|
| 1 | `run_interproscan` | `interproscan.sh` | Runs InterProScan (path in config `interpro`) on one proteome. One job per sample. | `{sample}_interproscan.tsv` |
| 2 | `clean_interproscan` | `clean_interpro.py` | Turns the raw output (one row per hit) into one row per gene, with one column per member database (Pfam, PANTHER, Gene3D, ...) plus InterPro accessions and GO terms. One job per sample. | `{sample}_interprosum.tsv` |
| 3 | `summarize_interproscan` | `interpro_summary.py` | Combines all samples into one table and adds the columns from `grouping_key.tsv`. If contig QC ran (see `comp_genomics/alien/`), it uses the cleaned tables for those samples. Runs once. | `all_interpro_summary.tsv` |
| 4 | `interpro_sum_stats` | `interpro_sum_stats.py` | Within one lineage (`interpro_groups` in config), compares each domain between HA and FL (or aerobic vs anaerobic) with t-tests and Mann-Whitney U. One job per lineage. | `{group}_ttest.tsv`, `{group}_mannwhitney.tsv` |
| 5 | `merge_interpro_stats` | `all_interpro_sum_stats.py` | Puts every lineage's results side by side in one wide table. `interpro_stat_type` picks Mann-Whitney or t-test; `ipr_compare_list` can limit it to chosen IPR IDs. Runs once. | `all_lineages_mannwhitney.tsv` |
| 6 | `plot_interpro` | `plot_interpro_ha_enriched.R` | Dot matrices of HA-enriched domains, functional category x lineage. Keeps domains with `log2fc >= interpro_plot_min_log2fc` that are BH-significant, in lineages with at least `interpro_plot_min_sig` such domains. Categories come from the curated `interpro_domain_categories` and `interpro_category_order` files. | `plots/fig_all_domains_summary.{pdf,png}`, `plots/fig_surface_convergence_summary.{pdf,png}`, plus tables |

## Notes

- Domains missing from `interpro_domain_categories` are written to
  `plots/uncategorised_domains.tsv`. With
  `interpro_plot_allow_uncategorised: false`, step 6 stops until you add them.
- `{sample}_interprosum.tsv` is also used by `comp_genomics/alien/`
  (alien annotation, coordinates, contig QC) and `comp_genomics/orthofinder/`.
