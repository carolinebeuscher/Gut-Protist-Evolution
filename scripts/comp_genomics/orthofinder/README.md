# OrthoFinder: orthogroups

Groups genes from all proteomes into orthogroups, tests which orthogroups
have different gene counts in host-associated (HA) vs free-living (FL)
species within each lineage, and annotates the significant ones with their
InterPro domains.

Runs on the BUSCO-filtered, length-filtered proteomes (see `data_cleaning/`).
Needs `grouping_key.tsv` and each sample's `{sample}_interprosum.tsv` (see
`gene_annotation/interproscan/`).

## Run order

| # | Snakemake rule | Script | What it does | Output |
|---|---|---|---|---|
| 1 | `run_orthofinder` | `orthofinder.sh` | Runs OrthoFinder on all proteomes together. `orthofinder_mode: fresh` starts over (backing up any earlier results first); `add` adds new samples to `orthofinder_prev_results`. Skipped if `existing_outputs.orthofinder` is set. | `Orthogroups.GeneCount.tsv`, `Orthogroups.tsv`, and more |
| 2 | `orthogroup_stats` | `orthogroup_stats.py` | Within one lineage (`ortho_groups`, default `interpro_groups`), compares gene counts per orthogroup between the labels of `ortho_compare_col` (default HA vs FL) with Mann-Whitney U and BH correction. `log2fc = log2((HA_mean + 1) / (FL_mean + 1))`. One job per lineage. | `orthogroup_stats/{group}/{group}_orthogroups.tsv` |
| 3 | `merge_orthogroup_stats` | `merge_orthogroup_stats.py` | Puts every lineage's results side by side, with the number of lineages where each orthogroup is significant, and significant in the `ortho_log2fc_filter` direction. Runs once. | `orthogroup_stats/all_lineages_orthogroups.tsv` |
| 4 | `select_target_orthogroups` | `select_target_orthogroups.py` | Picks the orthogroups to annotate per lineage: BH-significant with log2fc passing `ortho_log2fc_filter` (`>0` HA-enriched, `<0` FL-enriched, `any`). If `ortho_target_orthogroups` is set, that list is used for every lineage instead. | `{group}_target_orthogroups.txt`, `{group}_target_orthogroups.tsv` |
| 5 | `pull_orthogroup_annots` | `pull_all_annots.py` | Pulls the full InterProScan row for every gene in those orthogroups, including genes from other lineages in the same orthogroup. | `{group}_annots_in_orthogroups.tsv` |
| 6 | `annotate_orthogroup_stats` | `annotate_ortho_stats.py` | Adds `domain_ids` and `domain_names` to the target orthogroups' stats rows. One job per lineage. | `{group}_target_orthogroups_with_domains.tsv` |
| 7 | `combine_target_orthogroups` | (none: inside the rule) | Stacks every lineage's step 6 table into one, with a `group` column first. | `target_orthogroups_with_domains.tsv` |
| 8 | `plot_orthogroup_volcano` | `plot_orthogroup_volcano.R` | One volcano plot per lineage (log2fc vs -log10 BH p) from step 2, labelling the top `ortho_volcano_top_n` significant orthogroups. | `plots/orthogroup_volcano.{pdf,png}` |


