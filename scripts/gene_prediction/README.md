# Gene prediction

Turns genome assemblies (`.fna`) into proteomes (`.faa`) so every sample
enters the pipeline as proteins. Samples that already come as `.faa` skip
this step.

## Run order

| # | Snakemake rule | Script | What it does | Output |
|---|---|---|---|---|
| 1 | `gene_prediction` | `braker.sh` | Predicts genes with BRAKER. One job per `.fna` sample. | `{sample}.faa` in the protein directory |
| 1b | (same rule, fallback) | `metaeuk.sh` | Runs only if BRAKER fails or produces no proteins: predicts genes with MetaEuk instead. | MetaEuk proteins |
| 1c | (same rule, after MetaEuk) | `reduce_metaeuk_faa_name.py` | Shortens MetaEuk's long `\|`-delimited headers to their first 4 fields (e.g. `contig\|start\|end\|strand`) so InterProScan and KofamScan accept them. | `{sample}.faa` |

## Other rules that use these scripts

- `import_gene_prediction`: if `existing_outputs.braker` or
  `existing_outputs.metaeuk` in config points to an earlier run, copies those
  proteins in instead of predicting again. It also runs
  `reduce_metaeuk_faa_name.py` for MetaEuk output. Downstream rules can't
  tell the difference.
- `predicted_coordinates` (no script): copies each sample's gene annotation
  (BRAKER `augustus.hints.gtf` or MetaEuk `metaeuk_out.gff`) to the
  coordinates folder used by `comp_genomics/alien/`.

## Notes

- `braker.sh` can return a success exit code even when BRAKER failed, so the
  rule also checks that the protein file exists before deciding whether to
  fall back to MetaEuk.
- The next step is `data_cleaning/` (BUSCO).
