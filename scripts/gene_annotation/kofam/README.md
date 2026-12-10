# KofamScan: KEGG pathway and module completeness

Assigns KEGG orthologs (KOs) to each proteome, scores how complete each KEGG
pathway and module is, and tests which differ between host-associated (HA)
and free-living (FL) species, and between aerobic and anaerobic ones.

Runs on the BUSCO-filtered, length-filtered proteomes (see `data_cleaning/`)
and needs `grouping_key.tsv` (see `data_clustering/`). It also needs the two
KEGG reference tables in config, `pathway_hierarchy` and `pathway_module_ko`
(see `create_input_files/`).

## Run order

### Pathways (`kofam/`)

| # | Snakemake rule | Script | What it does | Output |
|---|---|---|---|---|
| 1 | `run_kofamscan` | `kofam.sh` | Runs KofamScan on one proteome. One job per sample. | `{sample}_ko_annotations.tsv` |
| 2 | `summarize_kofamscan` | `kofam_summary.py` | Combines all samples into one table of pathway completeness. Runs once. | `kofam_summary.tsv` |
| 3 | `pathway_summary_stats` | `pathways_summary_stats.py` | Joins step 2 with `pathway_hierarchy` and `grouping_key.tsv`, then gives per-pathway min/max/mean completeness for HA vs FL and aerobic vs anaerobic, tested with Mann-Whitney U and BH correction (all species pooled). | `pathway_sumstats.tsv` |
| 4 | `pull_kofam_pathways` | `pull_pathways.sh` | Keeps the top 10 pathways significant for HA vs FL in each of three groups (cofactors and vitamins, amino acid, lipid metabolism), sorted by MW statistic, plus anything in `forced_pathways`. | `key_pathways.tsv` |

### Modules (`kofam/KEGG_modules/`)

| # | Snakemake rule | Script | What it does | Output |
|---|---|---|---|---|
| 5 | `assess_modules` | `module_parser.py`, `join_tsv.py` | For each module in the key pathways, takes its KO definition from `pathway_module_ko`, uses `module_parser.py` to decide whether it is functional in each sample, then joins the results to `grouping_key.tsv` with `join_tsv.py`. One job per module. | `{module}_functionality.tsv` |
| 6 | `module_stats` | `module_stats.py` | Within one lineage (`module_groups`, default `interpro_groups`), tests whether functionality differs between HA and FL with Fisher's exact test and BH correction. Uses every module in the `module_pathway_groups` categories, not only the key pathways. One job per lineage. | `module_stats/{group}_module_stats.tsv` |
| 7 | `merge_module_stats` | `merge_module_stats.py` | Puts every lineage's results side by side, with the number of lineages where each module is significant. Runs once. | `module_stats/all_lineages_module_stats.tsv` |
| 8 | `lifestyle_module_stats` | `lifestyle_module_stats.py` | All lineages pooled: Fisher's exact tests for HA vs FL, aerobic vs anaerobic, and FL anaerobic vs HA anaerobic, to separate losses driven by oxygen from losses driven by host association. Uses the key-pathway modules from step 5. | `lifestyle_stats/{prefix}_all_modules.tsv`, `_summary.tsv`, `_o2_driven.tsv`, `_gut_specific.tsv`, `_gut_gains.tsv` |
| 9 | `plot_kofam_modules` | `lifestyle_module_heatmap.R` | Heatmap of % functional per module for FL aerobic, FL anaerobic and HA anaerobic species. The modules shown are set in the script's `MODULE_BLOCKS` (sterols, branched-chain amino acids). | `plots/lifestyle_module_heatmap.{pdf,png}` |

## Notes

- Steps 6-7 and step 8 are separate branches. Both need step 5, but neither
  needs the other.
- `pull_pathways.sh` uses column numbers to pick the HA vs FL test. To use
  aerobic vs anaerobic instead, change those column numbers.
