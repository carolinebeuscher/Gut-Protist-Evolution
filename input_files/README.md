# Input files

Reference tables, sample lists and gene coordinates that the Snakemake
pipeline reads. Each file is set by a key in `config.yaml`, written there as
`{root}/{project}/input_files/...`. To use a different file, change the
config key; the pipeline doesn't look for these by name.

## Sample sets: `nocil_*` and `cil_*`

There are two versions of each sample file:

- `nocil_*`: the project without the rumen ciliates.
- `cil_*`: the same plus the rumen ciliates from Xie et al. 2026 and from NCBI, as built by `add_rumen_ciliates/`.

To run with the ciliates, point all five keys below at the `cil_*` files.

| File | Config key | What it is |
|---|---|---|
| `{nocil,cil}_grouping_key.tsv` | `provided_grouping_key` | One row per sample: sample_id, species, taxonomy (genus to domain, clade_1-3), host_association (HA/FL), aerotolerance and genome_type (monoculture, MAG or SAG). Used by almost every stats and plot step. If this key is empty, the pipeline builds one instead (see `data_clustering/`). |
| `{nocil,cil}_species.txt` | `species_list` | Species names, one per line. Only used to build a grouping key. |
| `{nocil,cil}_HA.txt` | `HA_list` | Species that are host-associated; everything else is FL. |
| `{nocil,cil}_aerobic.txt` | `aerobic_list` | Species that are aerobic; everything else is anaerobic. |
| `{nocil,cil}_sample_key.tsv` | `sample_key` | sample_id <tab> species, no header. |

Other sample lists, not read by the pipeline:

| File | What it is |
|---|---|
| `ciliates.txt` | Sample IDs of the rumen ciliates, one per line. |
| `{nocil,cil}_alien_ipr.txt` | Cluster paths to each sample's `{sample}_alien_ipr.tsv`, one per line, for running the alien scripts by hand. |

## KEGG (used by `gene_annotation/kofam/`)

| File | Config key | What it is |
|---|---|---|
| `kegg_pathways.txt` | `kegg_pathway_ids` | KEGG pathway ID <tab> name (`ko00010`). |
| `kegg_orthology_pathways.txt` | `kegg_orth_and_pathway_corr` | Pathway ID <tab> KO, one KO per line. |
| `pathway_hierarchy.tsv` | `pathway_hierarchy` | Pathway, Group, Supergroup, Annot. The Pathway column must use the `ko00010` format. Built by `create_input_files/build_kegg_pathway_hierarchy.py`. |
| `pathway_module_ko.tsv` | `pathway_module_ko` | Pathway -> module -> KO links, with each module's KO definition. Built by `create_input_files/build_kegg_pathway_table.py` from the two `.txt` files above. |

## InterPro (used by `gene_annotation/interproscan/` and `comp_genomics/alien/`)

| File | Config key | What it is |
|---|---|---|
| `entry.list` | `ipr_entry_list`, `alien_domains_file` | Every InterPro entry: ENTRY_AC, ENTRY_TYPE, ENTRY_NAME. Used to name domains, and as the list of domains `alien_sum_stats` tests. |
| `domain_ids.txt` | `ipr_compare_list` | IPR IDs to include in the merged cross-lineage stats table, one per line. |
| `domain_categories.tsv` | `interpro_domain_categories` | Hand-curated: domain_name, category, surface_category. Groups domains into categories for the InterPro plots. |
| `category_order.tsv` | `interpro_category_order` | Order the categories appear in the InterPro plots, and whether each is plotted (`plot` = yes/no). |

## `hgt_tables/` (used by `comp_genomics/alien/`, HGT plots)

| File | Config key | What it is |
|---|---|---|
| `01_inventory_stramenopiles_L1.tsv`, `02_inventory_amoebozoa_L2.tsv`, `03_inventory_metamonada_L3.tsv`, `12_inventory_apicomplexans_L4.tsv` | `hgt_inventories` | Hand-curated candidate HGT domains for each lineage: Theme, Protein / domain, InterPro IDs, Notes. |
| `hgt_table_theme_map.tsv` | `hgt_theme_map` | Maps each lineage's inventory themes to the shared categories used in the HGT figures, with optional extra domain IDs. |

## `coordinates/` (used by `comp_genomics/alien/`)

Gene coordinates for samples that come as proteomes (`.faa`). Samples
assembled here from `.fna` get coordinates from gene prediction instead
(BRAKER or MetaEuk), so they don't need a file here.

| Folder | Config key | What goes in it |
|---|---|---|
| `coordinates/gtf/` | `gtf_dir` | `{sample_id}.gtf`, one per sample. |
| `coordinates/gtf/ciliate_gtf/` | (none) | The rumen ciliate GTFs from Xie et al. 2026. `add_rumen_ciliates.sh` unzips them into `ciliate_gtf/dec8/` and copies them, renamed to `{sample_id}.gtf`, into `ciliate_gtf/dec8/final/`. |
| `coordinates/gff/` | `gff_dir` | `{sample_id}.gff3` or `{sample_id}.gff`, one per sample (mostly NCBI GFF3s). |

The file name must be exactly the sample ID from the grouping key. If a
sample has both a GTF and a GFF, the GTF is used. Samples with neither get a
warning at startup and are left out of steps that need coordinates
(neighbouring-gene tests, contig QC). Set both keys to `""` to turn
coordinates off.

The pipeline only looks directly inside `gtf_dir`, not in its subfolders.
`gtf/ciliate_gtf/` is a subfolder, so the ciliate GTFs aren't found while
`gtf_dir` points at `coordinates/gtf`. When running with the ciliates, copy
or link the files from `ciliate_gtf/dec8/final/` into `coordinates/gtf/`.
