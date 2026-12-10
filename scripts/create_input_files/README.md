# Create input files: KEGG reference tables

One-time scripts that build the KEGG reference tables used by
`gene_annotation/kofam/`. Snakemake does not run them: run them by hand, put
the outputs in `input_files/`, and point config at them.

## Run order

The two scripts are independent; run them in either order.

| Script | What it does | Output | Config key |
|---|---|---|---|
| `build_kegg_pathway_hierarchy.py` | Downloads the KEGG pathway page and writes each pathway's group and supergroup (e.g. `00010`, Carbohydrate metabolism, Metabolism, Glycolysis / Gluconeogenesis). Needs internet, `requests` and `beautifulsoup4`. | `kegg_pathway_hierarchy.tsv` | `pathway_hierarchy` |
| `build_kegg_pathway_table.py` | From local pathway and KO-pathway files, plus the KEGG REST API for modules, writes every pathway -> module -> KO link. KOs in no module are kept with `module_id = NA`. | `pathway_module_ko.tsv` | `pathway_module_ko` |

## Usage

```bash
python3 build_kegg_pathway_hierarchy.py --output kegg_pathway_hierarchy.tsv

python3 build_kegg_pathway_table.py \
    --pathways   kegg_pathways.txt \
    --ko-pathway kegg_orthology_pathways.txt \
    --output     pathway_module_ko.tsv
```

