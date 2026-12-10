# Data cleaning: proteome quality filtering

Removes low-quality proteomes using BUSCO completeness, then removes very
short sequences, before any annotation runs.

## Run order

| # | Snakemake rule | Script | What it does | Output |
|---|---|---|---|---|
| 1 | `proteome_completeness` | `busco.sh` | Runs BUSCO in protein mode on one proteome. One job per sample. | `short_summary.specific.{sample}.txt` |
| 2 | `filter_proteomes` | `sum_busco.sh` | Combines every sample's BUSCO summary into one table. Runs once, after all BUSCO jobs. | `busco_summary.tsv` |
| 3 | `filter_proteomes` | `filter_busco.py` | Removes samples whose % complete is below the Tukey fence (Q1 - 1.5 x IQR) or below `busco_min_complete`. Removed `.faa` files are moved to a quarantine folder, not deleted. | `kept_samples.txt`, `removed_samples.txt` |
| 4 | `filter_short_seqs` | (none: `seqkit` inside the rule) | Drops sequences shorter than `min_seq_len` (default 50 aa), which cause spurious hits in the annotation tools. One job per kept sample. | `{filtered_faa_dir}/{sample}.faa` |
| 5 | `plot_busco` | `plot_busco_completeness.R` | % complete per sample, coloured by taxonomic group. The dashed line is `busco_min_complete`; x marks are the removed samples. | `plots/busco_completeness.{pdf,png}` |

## Notes

- Input comes from `gene_prediction/` (or `.faa` files supplied directly).
- Every annotation tool (`gene_annotation/`, `comp_genomics/`) reads the
  filtered proteomes from step 4.
