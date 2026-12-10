# Alien index: horizontal gene transfer (HGT) and contamination

Scores every gene for how much more similar it is to non-eukaryotic
sequences than to eukaryotic ones (the alien index). The scores are used two
ways: to find candidate HGT domains that are higher in host-associated (HA)
species, and to find contaminated contigs and remove them.

Runs on the BUSCO-filtered, length-filtered proteomes (see `data_cleaning/`).
Needs `grouping_key.tsv`, each sample's InterProScan and dbCAN annotations,
and gene coordinates (from `gene_prediction/` or `gtf_dir` / `gff_dir`).

## Run order

### 1. Alien scores (every sample)

| # | Snakemake rule | Script | What it does | Output |
|---|---|---|---|---|
| 1 | `run_diamond` | `diamond.sh` | Runs DIAMOND twice per sample: against itself and against the `diamond_db` database. | `{sample}_BS.out` (self), `{sample}_BN.out` (database) |
| 2 | `run_alien` | `alien_skip.sh` -> `alien_index_multiskip.py` | Computes the alien index for each gene, with `recipient` as the in-group (2759 = eukaryotes) and the taxa in `skip_lineages` ignored. Uses the ete3 `sqlite_taxa` database. | `{sample}_alien.tsv` |
| 3 | `alien_add_annotations` | `add_ipr_caz.py` | Adds each gene's InterProScan and dbCAN annotations to its alien score. | `{sample}_alien_ipr.tsv` |

### 2. Gene coordinates (only when coordinates are available)

| # | Snakemake rule | Script | What it does | Output |
|---|---|---|---|---|
| 4 | `build_combined_coords` | `build_combined_coords.py` | For each sample, finds which GTF/GFF feature type and ID attribute match its gene IDs best (using `coord_groupings.py`), extracts contig/start/end/strand (using `extract_gtf_coords.py`, `extract_gff3_coords.py` or, for MetaEuk, `extract_gff_coords.py`), and merges all samples into one file. | `coords/combined_coords.tsv`, `coord_choice_summary.tsv`, `needs_manual_review.txt` |

`coord_groupings.py`, `extract_gtf_coords.py`, `extract_gff3_coords.py` and
`extract_gff_coords.py` are imported by `build_combined_coords.py`, but each
can also be run on its own to check one sample.

### 3. Contig contamination QC (only for `contig_qc_groups`, default ciliates)

| # | Snakemake rule | Script | What it does | Output |
|---|---|---|---|---|
| 5 | `select_contig_qc_samples` | `select_group_samples.py` | Keeps only the samples in the chosen group(s). | `group_samples.txt`, `group_alien_paths.txt` |
| 6 | `contig_contamination_qc` | `contig_alien_qc.py` | Mean alien score per contig; flags contigs at or above `contig_qc_flag_threshold`. | `contig_qc_summary.tsv`, `sample_coverage.tsv` |
| 7 | `contig_contamination_pct` | `sample_contamination_pct.py` | % of contigs and genes flagged in each sample. | `pct_contamination.tsv` |
| 8 | `contigs_to_remove` | `contigs_to_remove.py` | Samples with at least `contig_qc_pct_threshold` % of contigs flagged are excluded entirely; the rest only lose their flagged contigs. | `contigs_to_remove.tsv`, `excluded_samples.txt` |
| 9 | `remove_contaminated_contigs` | `filter_clean_interpro.py`, `filter_clean_alien.py` | Writes cleaned InterProScan and alien tables without the removed contigs and samples. Later steps (including `gene_annotation/interproscan/`) use these cleaned tables for these samples. | `clean_interpro/{sample}_interprosum.clean.tsv`, `{sample}_alien.clean.tsv` |

### 4. HGT statistics

| # | Snakemake rule | Script | What it does | Output |
|---|---|---|---|---|
| 10 | `alien_sum_stats` | `alien_sum_stats.py` | Within one group (`alien_stats_groups`), for each domain in `alien_domains_file`: are alien scores different between HA and FL? And for genes above `alien_threshold`, is each one higher than its neighbouring genes (median/MAD Crawford-Howell test, FDR)? | `{group}_domain_level.tsv`, `{group}_gene_level.tsv`, `{group}_domain_coverage.tsv` |
| 11 | `filter_sig_alien_domains` | `filter_sig_alien_domains.py` | Keeps domains significant against neighbours in HA but not in FL, sorted by mean HA score. | `{group}_sig_alien_domains.tsv` |
| 12 | `combine_sig_alien_domains` | `filter_sig_alien_domains.py` | The same for all groups together. | `sig_alien_domains.tsv` |

### 5. Plots

| # | Snakemake rule | Script | What it does | Output |
|---|---|---|---|---|
| 13 | `plot_alien_hist` | `plot_alien_hist_by_group.R` | Alien score histograms per group, plus all groups overlaid, with the `alien_threshold` line. `alien_hist_tables` picks cleaned or raw tables. | `plots/alien_histograms/` |
| 14 | `hgt_tables_summary` | `hgt_tables_summary.py` | From the curated per-lineage inventories (`hgt_inventories`) and step 10 results: domains per functional category (`hgt_theme_map`) and how much each pair of lineages' candidate lists overlap (hypergeometric test, BH). Only if HGT plots are enabled. | `plots/hgt/table_*.tsv` |
| 15 | `plot_hgt` | `plot_hgt_category_matrix.R`, `plot_hgt_overlap.R` | Category matrix and pairwise overlap figures from step 14. | `plots/hgt/hgt_category_matrix.{pdf,png}`, `hgt_overlap.{pdf,png}` |
