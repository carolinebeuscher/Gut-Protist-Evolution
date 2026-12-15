"""
Snakemake workflow for host-associated protist convergent evolution

Requires: .fna genome files already downloaded.

Run (dry-run first):
    snakemake -s Snakefile.smk --profile profiles/slurm -n

Run:
    snakemake -s Snakefile.smk --profile profiles/slurm
"""

import os
import glob

configfile: "config/config.yaml"

#############################################################################
# Define directories and collect samples from the genome directory
#############################################################################
# Resolve {root} and {project} placeholders in all config string values.
# To switch users, change only config["root"] and config["project"].
_ROOT    = config["root"]
_PROJECT = config["project"]   # relative to root; full path = root/project

# config["outdir"] may itself use {root}/{project}; other paths may then
# use {outdir} so the whole output tree moves by changing one line.
_OUTDIR  = config["outdir"].format(root=_ROOT, project=_PROJECT)

def p(key):
    """Return config[key] with {root}, {project} and {outdir} substituted."""
    val = config[key]
    if isinstance(val, str):
        return val.format(root=_ROOT, project=_PROJECT, outdir=_OUTDIR)
    return val

def rp(val):
    """Resolve a raw config string value (for use inside rules)."""
    if isinstance(val, str):
        return val.format(root=_ROOT, project=_PROJECT, outdir=_OUTDIR)
    return val

GENOME_DIR      = p("genome_dir")
GP_OUTDIR       = p("gp_outdir")
OUTDIR          = p("outdir")
PROTEIN_DIR     = p("protein_dir")   # existing FAA directory; predicted FAAs land here too
KOFAM_OUTDIR    = p("kofam_outdir")
BUSCO_OUTDIR    = p("busco_outdir")
INTERPRO_OUTDIR = p("interproscan_outdir")
DBCAN_OUTDIR    = p("dbcan_outdir")
ORTHO_OUTDIR    = p("orthofinder_outdir")
DIAMOND_OUTDIR  = p("diamond_outdir")
ALIEN_OUTDIR    = p("alien_outdir")
FILTERED_FAA_DIR = p("filtered_faa_dir")

# Grouping key: if provided_grouping_key is set AND the file exists,
# downstream rules read that file directly (cluster_outdir is not needed).
# Otherwise (unset, or set but missing) get_taxonomy and add_clustering build
# taxonomy_raw.tsv + grouping_key.tsv in cluster_outdir.
# Downstream rules track the key's timestamp, so editing it reruns them.
_PROVIDED_KEY = p("provided_grouping_key") if config.get("provided_grouping_key") else ""
if _PROVIDED_KEY and not os.path.isfile(_PROVIDED_KEY):
    print(f"WARNING: provided_grouping_key not found: {_PROVIDED_KEY}\n"
          f"  Falling back to building it with get_taxonomy + add_clustering "
          f"in cluster_outdir.")
    _PROVIDED_KEY = ""
USE_PROVIDED_KEY = bool(_PROVIDED_KEY)

if USE_PROVIDED_KEY:
    GROUPING_KEY = _PROVIDED_KEY
    print(f"Grouping key: using provided {GROUPING_KEY}")
else:
    CLUSTER_OUTDIR = p("cluster_outdir")
    GROUPING_KEY   = os.path.join(CLUSTER_OUTDIR, "grouping_key.tsv")
    TAXONOMY_RAW   = os.path.join(CLUSTER_OUTDIR, "taxonomy_raw.tsv")

# Samples that need gene prediction (have .fna but no .faa yet)
FNA_SAMPLES = [
    os.path.basename(f).replace(".fna", "")
    for f in sorted(glob.glob(os.path.join(GENOME_DIR, "*.fna")))
]

# Samples with existing .faa files (already downloaded/predicted)
FAA_SAMPLES = [
    os.path.basename(f).replace(".faa", "")
    for f in sorted(glob.glob(os.path.join(PROTEIN_DIR, "*.faa")))
]

# Full sample set: union of both, preserving order (fna first, then faa-only)
SAMPLES = FNA_SAMPLES + [s for s in FAA_SAMPLES if s not in FNA_SAMPLES]

if not SAMPLES:
    raise ValueError(
        f"No samples found.\n"
        f"  genome_dir ({GENOME_DIR}): {len(FNA_SAMPLES)} .fna files\n"
        f"  protein_dir ({PROTEIN_DIR}): {len(FAA_SAMPLES)} .faa files"
    )

print(f"Samples: {len(FNA_SAMPLES)} from .fna + "
      f"{len(FAA_SAMPLES)} from .faa = {len(SAMPLES)} total")


#############################################################################
# Gene coordinates (GTF/GFF) for every sample
#############################################################################
# Every sample gets one coordinate file at COORDS(sample):
#     {outdir}/comparative_genomics/alien/coordinates/{sample}.coords
#   - Samples that need gene prediction (have a .fna): copied from the
#     predictor's own annotation, matching the proteins in {sample}.faa
#         BRAKER  -> braker/Augustus/augustus.hints.gtf   (GTF)
#         MetaEuk -> metaeuk/metaeuk_out.gff     (GFF)
#   - All other samples: copied from gtf_dir/{sample}.gtf, or
#     gff_dir/{sample}.gff3 / {sample}.gff. A sample with neither gets a
#     WARNING at startup and is left out of COORD_SAMPLES (no .coords file).
#   - gtf_dir and gff_dir can each be one directory or a list of them.
#     Directories are searched in order (all gtf_dir, then all gff_dir) and
#     the first file found is used; a sample found more than once gets a
#     WARNING naming the file that was used. Subfolders are not searched.
# Downstream rules that need coordinates should loop over samples with
#     [s for s in <samples> if has_coords(s)]
# so samples without coordinates are skipped instead of failing.
# The file keeps its original format (GTF or GFF). To tell them apart
# downstream, check column 9: GTF has  gene_id "x";  GFF has  ID=x;
# Leave both gtf_dir and gff_dir empty ("") to turn this off.
#############################################################################
import re

def _coord_dirs(key):
    """config[key] as a list of resolved directories ("" / [] = none)."""
    val = config.get(key) or []
    if isinstance(val, str):
        val = [val]
    dirs = [rp(d).rstrip("/") for d in val if d]
    for d in dirs:
        if not os.path.isdir(d):
            print(f"WARNING: {key} directory not found: {d}")
    return dirs

GTF_DIRS  = _coord_dirs("gtf_dir")
GFF_DIRS  = _coord_dirs("gff_dir")
COORDS_ENABLED = bool(GTF_DIRS or GFF_DIRS)
# predicted_coordinates also saves each gene-predicted sample's GTF/GFF into
# the first gtf_dir / gff_dir, so later runs without the .fna still find it
SAVE_PREDICTED_COORDS = bool(config.get("save_predicted_coords", True))
COORD_DIR = os.path.join(OUTDIR, "comparative_genomics", "alien", "coordinates")

def COORDS(sample):
    """Path to a sample's coordinate file (use in downstream rule inputs)."""
    return os.path.join(COORD_DIR, f"{sample}.coords")

def _sample_regex(names):
    """Wildcard regex matching exactly these sample names (nothing if empty)."""
    return "|".join(re.escape(n) for n in names) if names else "(?!)"

def _find_provided_coords(sample):
    candidates = [os.path.join(d, f"{sample}.gtf") for d in GTF_DIRS]
    candidates += [os.path.join(d, f"{sample}{ext}")
                   for d in GFF_DIRS for ext in (".gff3", ".gff")]
    return [c for c in candidates if os.path.isfile(c)]

PROVIDED_COORDS = {}   # sample -> provided GTF/GFF path (non-gene-prediction samples)
MISSING_COORDS  = []   # non-gene-prediction samples with no GTF/GFF
if COORDS_ENABLED:
    _missing_coords = []
    for _s in SAMPLES:
        if _s in FNA_SAMPLES:
            continue            # coordinates come from gene prediction
        _hits = _find_provided_coords(_s)
        if not _hits:
            _missing_coords.append(_s)
            continue
        if len(_hits) > 1:
            print(f"WARNING: {_s} has multiple coordinate files; using {_hits[0]}\n"
                  f"  (also found: {', '.join(_hits[1:])})")
        PROVIDED_COORDS[_s] = _hits[0]

    MISSING_COORDS = _missing_coords
    if _missing_coords:
        print(
            f"WARNING: {len(_missing_coords)} sample(s) do not need gene prediction "
            f"(no .fna in genome_dir) but have no coordinate file; they will be "
            f"skipped by rules that need coordinates.\n"
            f"  Looked for:  <sample>.gtf in {', '.join(GTF_DIRS) or '(gtf_dir unset)'}\n"
            f"               <sample>.gff3 or .gff in {', '.join(GFF_DIRS) or '(gff_dir unset)'}\n"
            f"  Missing: {', '.join(_missing_coords)}"
        )
    print(f"Coordinates: {len(FNA_SAMPLES)} from gene prediction + "
          f"{len(PROVIDED_COORDS)} provided + {len(_missing_coords)} missing")

# Samples that will have a {sample}.coords file
COORD_SAMPLES = set(FNA_SAMPLES) | set(PROVIDED_COORDS) if COORDS_ENABLED else set()

def has_coords(sample):
    """True if COORDS(sample) can be built (use to filter downstream sample lists)."""
    return sample in COORD_SAMPLES


#############################################################################
# Optional: reuse existing tool outputs  (config["existing_outputs"])
#############################################################################
# For each tool, if config["existing_outputs"][tool] points to a directory,
# any sample whose output is already there is NOT re-run: downstream rules
# read the existing file in place (no copy/symlink). Samples missing from
# that directory fall back to running the tool as normal.
#
# Files must keep the workflow's filenames (downstream scripts parse sample
# names from them), but may be laid out either way:
#     <dir>/<sample>/<file>   (same layout this workflow writes)
#     <dir>/<file>            (flat)
#
# OrthoFinder is all-or-nothing: point it at a Results_* directory that
# contains Orthogroups/Orthogroups.tsv and Orthogroups/Orthogroups.GeneCount.tsv
# and run_orthofinder is not defined at all.
#############################################################################
import re

EXISTING_FILENAMES = {
    "busco":        ["short_summary.specific.{sample}.txt"],
    "kofamscan":    ["{sample}_ko_annotations.tsv"],
    "interproscan": ["{sample}_interproscan.tsv"],
    "dbcan":        ["{sample}_overview.txt"],
    "diamond":      ["{sample}_BS.out", "{sample}_BN.out"],
    "alien":        ["{sample}_alien.tsv"],
}

def _existing_dir(tool):
    """Resolved existing-output directory for a tool, or "" if unset."""
    d = rp((config.get("existing_outputs") or {}).get(tool) or "").rstrip("/")
    if d and not os.path.isdir(d):
        raise ValueError(f"existing_outputs.{tool} is set but is not a directory: {d}")
    return d

def _find_existing(tool, sample):
    """Return {filename_template: path} if every file this tool needs for
    `sample` exists (and is non-empty) in the tool's existing dir, else None."""
    d = _existing_dir(tool)
    if not d:
        return None
    hits = {}
    for tmpl in EXISTING_FILENAMES[tool]:
        fname = tmpl.format(sample=sample)
        for cand in (os.path.join(d, sample, fname), os.path.join(d, fname)):
            if os.path.isfile(cand) and os.path.getsize(cand) > 0:
                hits[tmpl] = cand
                break
        else:
            return None
    return hits

# EXISTING[tool][sample] = {filename_template: path}
EXISTING = {}
for _tool in EXISTING_FILENAMES:
    EXISTING[_tool] = {}
    _d = _existing_dir(_tool)
    if _d:
        for _s in SAMPLES:
            _hit = _find_existing(_tool, _s)
            if _hit:
                EXISTING[_tool][_s] = _hit
        print(f"existing_outputs.{_tool}: reusing {len(EXISTING[_tool])}/{len(SAMPLES)} samples from {_d}")
        if not EXISTING[_tool]:
            print(f"  WARNING: no matching files found — check the directory and "
                  f"that files are named {EXISTING_FILENAMES[_tool]}")

def existing_or(tool, tmpl, default):
    """Return a function sample -> path: the existing file if one was found
    for that sample, otherwise the workflow's own output path (`default`,
    a path template containing {sample})."""
    def resolve(sample):
        hit = EXISTING[tool].get(sample)
        return hit[tmpl] if hit else default.format(sample=sample)
    return resolve

def run_constraint(tool):
    """Wildcard regex for a tool's run rule that excludes samples with
    existing outputs, so Snakemake can never schedule (and overwrite) them,
    even when existing_outputs points at the workflow's own outdir.
    Relies on each run rule's outputs living under .../{sample}/..."""
    names = sorted(EXISTING[tool])
    if not names:
        return "[^/]+"
    alt = "|".join(re.escape(n) for n in names)
    return rf"(?!(?:{alt})/)[^/]+"

# Per-sample path resolvers used by downstream rules
BUSCO_SUMMARY  = existing_or("busco", "short_summary.specific.{sample}.txt",
    os.path.join(BUSCO_OUTDIR, "{sample}", "short_summary.specific.{sample}.txt"))
KOFAM_ANNOT    = existing_or("kofamscan", "{sample}_ko_annotations.tsv",
    os.path.join(KOFAM_OUTDIR, "{sample}", "{sample}_ko_annotations.tsv"))
INTERPRO_RAW   = existing_or("interproscan", "{sample}_interproscan.tsv",
    os.path.join(INTERPRO_OUTDIR, "{sample}", "{sample}_interproscan.tsv"))
DBCAN_OVERVIEW = existing_or("dbcan", "{sample}_overview.txt",
    os.path.join(DBCAN_OUTDIR, "{sample}", "{sample}_overview.txt"))
DIAMOND_BS     = existing_or("diamond", "{sample}_BS.out",
    os.path.join(DIAMOND_OUTDIR, "{sample}", "{sample}_BS.out"))
DIAMOND_BN     = existing_or("diamond", "{sample}_BN.out",
    os.path.join(DIAMOND_OUTDIR, "{sample}", "{sample}_BN.out"))
ALIEN_TSV      = existing_or("alien", "{sample}_alien.tsv",
    os.path.join(ALIEN_OUTDIR, "{sample}", "{sample}_alien.tsv"))

# OrthoFinder (whole-dataset run, so all-or-nothing)
ORTHO_EXISTING  = _existing_dir("orthofinder")
ORTHO_RESULTS   = ORTHO_EXISTING or os.path.join(ORTHO_OUTDIR, "Results_here")
ORTHO_GENECOUNT = os.path.join(ORTHO_RESULTS, "Orthogroups", "Orthogroups.GeneCount.tsv")
ORTHO_OG_TSV    = os.path.join(ORTHO_RESULTS, "Orthogroups", "Orthogroups.tsv")
ORTHO_DONE      = [] if ORTHO_EXISTING else [os.path.join(ORTHO_OUTDIR, "run_orthofinder.done")]
if ORTHO_EXISTING:
    for _f in (ORTHO_GENECOUNT, ORTHO_OG_TSV):
        if not os.path.isfile(_f):
            raise ValueError(
                f"existing_outputs.orthofinder is set but {_f} is missing.\n"
                f"  Point it at a Results_* directory (the one containing Orthogroups/).")
    print(f"existing_outputs.orthofinder: reusing {ORTHO_RESULTS} (run_orthofinder disabled)")

# Orthogroup stats + annotation (ortho_cmds.sh)
ORTHO_STATS_OUTDIR  = (p("ortho_stats_outdir") if config.get("ortho_stats_outdir")
                       else os.path.join(ORTHO_OUTDIR, "orthogroup_stats"))
ORTHO_COMPARE_COL   = config.get("ortho_compare_col", "host_association")
ORTHO_LOG2FC_FILTER = str(config.get("ortho_log2fc_filter", ">0"))
ORTHO_TARGET_FILE   = p("ortho_target_orthogroups") if config.get("ortho_target_orthogroups") else ""

# Gene prediction (BRAKER / MetaEuk) — only for samples with a .fna.
# Predictor files have generic names (no sample in the filename), so each
# sample needs its own folder; the flat <dir>/<file> layout is NOT accepted:
#     <dir>/<sample>/braker/Augustus/<file>   (same layout gp_outdir uses)
#     <dir>/<sample>/<file>
# Needed: the protein file, plus the coordinate file when gtf_dir/gff_dir
# are set. BRAKER is preferred if a sample is found in both.
# A found sample skips gene_prediction; import_gene_prediction copies its
# proteins into protein_dir (MetaEuk headers reduced as usual) and writes
# gene_prediction.done, and predicted_coordinates reads its GTF/GFF in place.
GP_EXISTING_FILES = {
    "braker":  {"sub": "braker/Augustus", "faa": "augustus.hints.aa", "coords": "augustus.hints.gtf"},
    "metaeuk": {"sub": "metaeuk", "faa": "metaeuk_out.fas",   "coords": "metaeuk_out.gff"},
}

def _find_existing_gp(tool, sample):
    """{'tool','faa','coords'} if this predictor's files exist for sample, else None."""
    d = _existing_dir(tool)
    if not d:
        return None
    spec   = GP_EXISTING_FILES[tool]
    needed = ["faa"] + (["coords"] if COORDS_ENABLED else [])
    for base in (os.path.join(d, sample, spec["sub"]), os.path.join(d, sample)):
        paths = {k: os.path.join(base, spec[k]) for k in ("faa", "coords")}
        if all(os.path.isfile(paths[k]) and os.path.getsize(paths[k]) > 0 for k in needed):
            return {"tool": tool, **paths}
    return None

GP_EXISTING = {}   # sample -> {'tool', 'faa', 'coords'}
for _tool in ("braker", "metaeuk"):          # braker first = preferred
    _d = _existing_dir(_tool)
    if not _d:
        continue
    _n = 0
    for _s in FNA_SAMPLES:
        if _s in GP_EXISTING:
            continue
        _hit = _find_existing_gp(_tool, _s)
        if _hit:
            GP_EXISTING[_s] = _hit
            _n += 1
    print(f"existing_outputs.{_tool}: reusing {_n}/{len(FNA_SAMPLES)} .fna samples from {_d}")
    if not _n:
        _need = GP_EXISTING_FILES[_tool]
        print(f"  WARNING: none found — expected <dir>/<sample>/{_need['sub']}/{_need['faa']}"
              + (f" and {_need['coords']}" if COORDS_ENABLED else ""))

GP_RUN_SAMPLES = [s for s in FNA_SAMPLES if s not in GP_EXISTING]

def GP_FILE(sample, tool, key):
    """Path to a predictor's 'faa' or 'coords' file for sample: the existing
    file if that tool's output was reused, else the workflow's own path."""
    hit = GP_EXISTING.get(sample)
    if hit and hit["tool"] == tool:
        return hit[key]
    spec = GP_EXISTING_FILES[tool]
    return os.path.join(GP_OUTDIR, sample, spec["sub"], spec[key])

### HELPER FUNCTIONS ###
#############################################################################
# Grouping helper functions
# resolve per-group column from config group lists 
#       - config["dbcan_groups"]
#       - config["interpro_groups"] 
# They are lists of {group: "Metamonada", col: "clade"} dicts, allowing 
# each group to be looked up in a different column.
# 
# ie metamonada and amoebozoa are in a different clade than stramenopiles, 
# apicomplexans, and ciliates in ncbi so when grouping_key.tsv is created and
# used, we can't just sort on one column
#############################################################################
def _group_col_map(group_list):
    """Return {group_value: col_name} from a list of {group, col} dicts."""
    return {entry["group"]: entry["col"] for entry in (group_list or [])}

def _group_names(group_list):
    """Return just the group name strings from a {group, col} list."""
    return [entry["group"] for entry in (group_list or [])]

DBCAN_GROUP_COL_MAP   = _group_col_map(config.get("dbcan_groups",   []))
INTERPRO_GROUP_COL_MAP = _group_col_map(config.get("interpro_groups", []))
DBCAN_GROUPS          = _group_names(config.get("dbcan_groups",   []))
INTERPRO_GROUPS       = _group_names(config.get("interpro_groups", []))

# orthogroup_stats lineages (default: same as interpro_groups)
_ORTHO_GROUP_LIST   = config.get("ortho_groups") or config.get("interpro_groups", [])
ORTHO_GROUP_COL_MAP = _group_col_map(_ORTHO_GROUP_LIST)
ORTHO_GROUPS        = _group_names(_ORTHO_GROUP_LIST)

# KEGG module stats
#   - lineage module stats (per group in module_groups, default
#     interpro_groups): every module in every pathway of the
#     module_pathway_groups categories (+ forced_pathways), worked out here
#     from pathway_hierarchy + pathway_module_ko — NOT filtered by the pooled
#     HA vs FL pathway test.
#   - lifestyle module stats: the modules of key_pathways.tsv (the pooled
#     pathway selection, get_modules() below).
import csv as _csv
_MODULE_GROUP_LIST   = config.get("module_groups") or config.get("interpro_groups", [])
MODULE_GROUP_COL_MAP = _group_col_map(_MODULE_GROUP_LIST)
MODULE_GROUPS        = _group_names(_MODULE_GROUP_LIST)
MODULE_COMPARE_COL   = config.get("module_compare_col", "host_association")
MODULE_PATHWAY_GROUPS = list(config.get("module_pathway_groups") or [
    "Metabolism of cofactors and vitamins", "Amino acid metabolism", "Lipid metabolism"])
MODULE_STATS_OUTDIR  = os.path.join(KOFAM_OUTDIR, "module_stats")
LIFESTYLE_OUTDIR     = os.path.join(KOFAM_OUTDIR, "lifestyle_stats")
LIFESTYLE_PREFIX     = config.get("lifestyle_prefix", "lifestyle")

def _lineage_modules():
    with open(rp(config["pathway_hierarchy"])) as fh:
        pathways = {r["Pathway"].strip() for r in _csv.DictReader(fh, delimiter="\t")
                    if r.get("Group", "").strip() in MODULE_PATHWAY_GROUPS}
    if config.get("forced_pathways"):
        with open(rp(config["forced_pathways"])) as fh:
            pathways |= {l.strip() for l in fh if l.strip()}
    with open(rp(config["pathway_module_ko"])) as fh:
        return sorted({r["module_id"].strip() for r in _csv.DictReader(fh, delimiter="\t")
                       if r.get("pathway_id", "").strip() in pathways
                       and r.get("module_id", "").strip() not in ("", "NA")})

LINEAGE_MODULES = _lineage_modules()
print(f"Lineage module stats: {len(LINEAGE_MODULES)} modules from "
      f"{len(MODULE_PATHWAY_GROUPS)} pathway categories x {len(MODULE_GROUPS)} lineages")

# alien_sum_stats groups (default: same groups as interpro_groups).
# alien_sum_stats.py assigns groups itself from the grouping key, so only
# these names are valid:
_ALIEN_GROUP_CHOICES = ["Ciliates", "Apicomplexa", "Stramenopiles", "Amoebozoa",
                        "Metamonada", "Eukaryota", "Other"]
ALIEN_STATS_GROUPS = list(config.get("alien_stats_groups") or INTERPRO_GROUPS)
_bad_alien_groups = [g for g in ALIEN_STATS_GROUPS if g not in _ALIEN_GROUP_CHOICES]
if _bad_alien_groups:
    raise ValueError(f"alien_stats_groups: {_bad_alien_groups} not allowed; "
                     f"choose from {_ALIEN_GROUP_CHOICES}")
ALIEN_STATS_OUTDIR = (p("alien_stats_outdir") if config.get("alien_stats_outdir")
                      else os.path.join(OUTDIR, "comparative_genomics", "alien", "alien_sum_stats"))
COMBINED_COORDS    = os.path.join(ALIEN_STATS_OUTDIR, "coords", "combined_coords.tsv")

# Contig contamination QC + removal (get_cils), only for the samples in
# contig_qc_groups. [] turns it off. Needs coordinates.
CONTIG_QC_GROUPS  = list(config.get("contig_qc_groups",
                                    [{"group": "Ciliates", "col": "taxonomic_group"}]) or [])
CONTIG_QC_GROUP_ARGS = " ".join(f'"{g["group"]}:{g["col"]}"' for g in CONTIG_QC_GROUPS)
CONTIG_QC_ENABLED = COORDS_ENABLED and bool(CONTIG_QC_GROUPS)
CONTIG_QC_OUTDIR  = (p("contig_qc_outdir") if config.get("contig_qc_outdir")
                     else os.path.join(OUTDIR, "comparative_genomics", "alien", "contig_qc"))
CLEAN_INTERPRO_DIR = os.path.join(CONTIG_QC_OUTDIR, "clean_interpro")
CLEAN_ALIEN_DIR    = os.path.join(CONTIG_QC_OUTDIR, "clean_alien")
CONTIG_QC_EXCLUDED = config.get("contig_qc_excluded", "drop")   # drop | raw
if CONTIG_QC_EXCLUDED not in ("drop", "raw"):
    raise ValueError(f"contig_qc_excluded must be 'drop' or 'raw', got {CONTIG_QC_EXCLUDED!r}")

# Plots (rules at the end of this file, "PLOTS" section)
#   Each tool's figures go in <that tool's outdir>/plots/. The main PDF of
#   each is also copied into plot_outdir (default {outdir}/plots) so all
#   figures can be looked at in one place.
PLOT_OUTDIR       = p("plot_outdir") if config.get("plot_outdir") else os.path.join(OUTDIR, "plots")
BUSCO_PLOT_DIR    = os.path.join(BUSCO_OUTDIR, "plots")
KOFAM_PLOT_DIR    = os.path.join(KOFAM_OUTDIR, "plots")
INTERPRO_PLOT_DIR = os.path.join(INTERPRO_OUTDIR, "plots")
DBCAN_PLOT_DIR    = os.path.join(DBCAN_OUTDIR, "plots")
ORTHO_PLOT_DIR    = os.path.join(ORTHO_OUTDIR, "plots")
ALIEN_PLOT_DIR    = os.path.join(ALIEN_OUTDIR, "plots")
HGT_PLOT_DIR      = os.path.join(ALIEN_PLOT_DIR, "hgt")

# alien score histograms: "clean" = the {sample}_alien_ipr.tsv tables that
# alien_sum_stats uses (contaminated contigs removed where contig QC ran);
# "raw" = the original {sample}_alien.tsv of every BUSCO-filtered sample
ALIEN_HIST_TABLES = config.get("alien_hist_tables", "clean")
if ALIEN_HIST_TABLES not in ("clean", "raw"):
    raise ValueError(f"alien_hist_tables must be 'clean' or 'raw', got {ALIEN_HIST_TABLES!r}")

# Candidate HGT figures (hgt_tables_summary -> plot_hgt): curated per-lineage
# inventories matched to an alien_sum_stats group. Needs coordinates
# (alien_sum_stats); off if hgt_inventories is [] or hgt_theme_map is "".
HGT_INVENTORIES = list(config.get("hgt_inventories") or [])
for _e in HGT_INVENTORIES:
    if not all(k in _e for k in ("label", "alien_group", "inventory")):
        raise ValueError(f"hgt_inventories entries need label, alien_group and inventory: {_e}")
    if _e["alien_group"] not in ALIEN_STATS_GROUPS:
        raise ValueError(f"hgt_inventories: alien_group {_e['alien_group']!r} is not in "
                         f"alien_stats_groups {ALIEN_STATS_GROUPS}")
HGT_ENABLED = COORDS_ENABLED and bool(HGT_INVENTORIES) and bool(config.get("hgt_theme_map"))

# main PDFs copied to PLOT_OUTDIR (all of these are in rule all)
PLOT_FILES = [os.path.join(PLOT_OUTDIR, f) for f in (
    "busco_completeness.pdf",
    "kofam_lifestyle_module_heatmap.pdf",
    "interpro_all_domains.pdf",
    "interpro_surface_domains.pdf",
    "dbcan_ha_enriched.pdf",
    "orthogroup_volcano.pdf",
    "alien_score_histograms.pdf",
)] + ([os.path.join(PLOT_OUTDIR, f) for f in ("hgt_category_matrix.pdf", "hgt_overlap.pdf")]
      if HGT_ENABLED else [])


# Which InterProScan table downstream rules read for each sample:
#   - contig QC off, or sample not in contig_qc_groups -> original
#     {sample}_interprosum.tsv
#   - sample cleaned by remove_contaminated_contigs    -> its
#     clean_interpro/{sample}_interprosum.clean.tsv
#   - sample excluded entirely (excluded_samples.txt)  -> left out of the
#     aggregate InterPro-based steps (contig_qc_excluded: drop), or its
#     original table (contig_qc_excluded: raw)
# build_combined_coords and the contig QC rules themselves always use the
# original tables (they run before the cleaning).
def _raw_interpro(sample):
    return os.path.join(INTERPRO_OUTDIR, sample, f"{sample}_interprosum.tsv")

def _read_list(path):
    with open(path) as fh:
        return {l.strip() for l in fh if l.strip()}

from snakemake.exceptions import IncompleteCheckpointException
from snakemake.io import checkpoint_target

def _contig_qc_output(key):
    """Path of one of remove_contaminated_contigs' outputs, waiting for it.
    checkpoints.X.get() only checks whether the checkpoint is already
    scheduled, not whether its files exist. Because this checkpoint sits
    downstream of filter_proteomes, it can be missing from the schedule when
    the inputs are first worked out, and get() then returns early. If the
    file isn't there, tell Snakemake to wait for the checkpoint."""
    ck = checkpoints.remove_contaminated_contigs
    path = getattr(ck.get().output, key)
    if not os.path.exists(path):
        raise IncompleteCheckpointException(ck.rule, checkpoint_target(path))
    return path

# Only read files the checkpoint itself writes, so Snakemake reruns it if
# any of them are missing instead of reading a half-finished contig_qc folder.
def _contig_qc_excluded_samples():
    """Samples excluded by contig QC (waits for the checkpoint); empty if off."""
    if not CONTIG_QC_ENABLED:
        return set()
    return _read_list(_contig_qc_output("excluded"))

def interpro_table(sample):
    """Cleaned table if remove_contaminated_contigs wrote one, else the original."""
    if not CONTIG_QC_ENABLED:
        return _raw_interpro(sample)
    cleaned = _read_list(_contig_qc_output("cleaned"))
    if sample in cleaned:
        return os.path.join(CLEAN_INTERPRO_DIR, f"{sample}_interprosum.clean.tsv")
    return _raw_interpro(sample)

def interpro_samples(wildcards):
    """Filtered samples for aggregate InterPro-based steps, minus samples
    excluded by contig QC when contig_qc_excluded is 'drop'."""
    samples = get_filtered_samples(wildcards)
    if CONTIG_QC_EXCLUDED == "drop":
        excluded = _contig_qc_excluded_samples()
        samples = [s for s in samples if s not in excluded]
    return samples

def interpro_tables(wildcards):
    return [interpro_table(s) for s in interpro_samples(wildcards)]

# Same idea for the alien tables: remove_contaminated_contigs also writes
# clean_alien/{sample}_alien.clean.tsv for the QC'd samples it cleaned.
# alien_add_annotations reads that where it exists (so {sample}_alien_ipr.tsv
# and alien_sum_stats are cleaned too), otherwise ALIEN_TSV. The contig QC
# rules themselves always use the original alien tables.
def alien_table(sample):
    """Cleaned alien table if remove_contaminated_contigs wrote one, else the original."""
    if not CONTIG_QC_ENABLED:
        return ALIEN_TSV(sample)
    cleaned = _read_list(_contig_qc_output("alien_cleaned"))
    if sample in cleaned:
        return os.path.join(CLEAN_ALIEN_DIR, f"{sample}_alien.clean.tsv")
    return ALIEN_TSV(sample)


# module helper function:
# read checkpoint output to get the list of modules to assess
############################################################################
def get_modules(wildcards):
    """
    Reads key_pathways.tsv (produced by the pull_kofam_pathways checkpoint) to get
    the list of significant pathway IDs (column "Pathway"), then maps each pathway
    to its KEGG module ID(s) via pathway_module_ko.tsv ("pathway_id" -> "module_id"),
    excluding NA. key_pathways.tsv itself is pathway-keyed, not module-keyed, so this
    join is required — it is not a plain column read.
    Returns a sorted list of unique module IDs.
    """
    import csv
    tsv = checkpoints.pull_kofam_pathways.get(**wildcards).output.pathway_list
    pathways = set()
    with open(tsv) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            pid = row.get("Pathway", "").strip()
            if pid and pid != "NA":
                pathways.add(pid)

    modules = set()
    with open(rp(config["pathway_module_ko"])) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            pid = row.get("pathway_id", "").strip()
            mid = row.get("module_id", "").strip()
            if pid in pathways and mid and mid != "NA":
                modules.add(mid)
    return sorted(modules)


def get_filtered_samples(wildcards):
    """
    Reads kept_samples.txt produced by the filter_proteomes checkpoint.
    Returns the list of samples that passed BUSCO quality filtering.
    All downstream rules that operate on .faa files use this instead of SAMPLES,
    so quarantined samples are automatically excluded from the rest of the DAG.
    """
    kept_file = checkpoints.filter_proteomes.get(**wildcards).output.kept
    with open(kept_file) as fh:
        # kept_samples.txt contains short_summary filenames; extract sample name
        samples = []
        for line in fh:
            line = line.strip()
            if line:
                # e.g. "short_summary.specific.Gint.txt" -> "Gint"
                name = line.replace("short_summary.specific.", "").replace(".txt", "")
                samples.append(name)
    return samples


############################################################################
# Target rule!!
#      Collects full DAG
############################################################################
rule all:
    input:
        # ── Gene prediction (only for samples with .fna files) ──────────────
        expand(
            os.path.join(GP_OUTDIR, "{sample}", "gene_prediction.done"),
            sample=FNA_SAMPLES,
        ),

        # ── BUSCO completeness ────────────────────────────────────────────────
        os.path.join(BUSCO_OUTDIR, "busco_summary.tsv"),

        # ── Grouping key ──────────────────────────────────────────────────────
        GROUPING_KEY,

        # ── KofamScan (filtered samples only) ────────────────────────────────
        os.path.join(KOFAM_OUTDIR, "kofam_summary.tsv"),
        os.path.join(KOFAM_OUTDIR, "pathway_sumstats.tsv"),

        # ── Module assessment (checkpoint-gated) ─────────────────────────────
        lambda wc: expand(
            os.path.join(KOFAM_OUTDIR, "module_results", "{module}_functionality.tsv"),
            module=get_modules(wc),
        ),
        # lineage module stats (option B module set) + pooled lifestyle stats (A)
        expand(os.path.join(KOFAM_OUTDIR, "module_results", "{module}_functionality.tsv"),
               module=LINEAGE_MODULES),
        expand(os.path.join(MODULE_STATS_OUTDIR, "{group}_module_stats.tsv"), group=MODULE_GROUPS),
        os.path.join(MODULE_STATS_OUTDIR, "all_lineages_module_stats.tsv"),
        os.path.join(LIFESTYLE_OUTDIR, f"{LIFESTYLE_PREFIX}_all_modules.tsv"),

        # ── InterProScan ──────────────────────────────────────────────────────
        os.path.join(INTERPRO_OUTDIR, "all_interpro_summary.tsv"),
        expand(
            os.path.join(INTERPRO_OUTDIR, "stats", "{group}_mannwhitney.tsv"),
            group=INTERPRO_GROUPS,
        ),
        os.path.join(INTERPRO_OUTDIR, "stats", "all_lineages_"
                     + config.get("interpro_stat_type", "mannwhitney") + ".tsv"),

        # ── dbCAN ─────────────────────────────────────────────────────────────
        os.path.join(DBCAN_OUTDIR, "dbcan_combined.tsv"),
        expand(
            os.path.join(DBCAN_OUTDIR, "stats", "{group}_dbcan_stats.tsv"),
            group=DBCAN_GROUPS,
        ),
        os.path.join(DBCAN_OUTDIR, "stats", "all_lineages_dbcan_stats.tsv"),

        # ── OrthoFinder: orthogroup stats + domain annotation ────────────────
        os.path.join(ORTHO_STATS_OUTDIR, "all_lineages_orthogroups.tsv"),
        os.path.join(ORTHO_STATS_OUTDIR, "target_orthogroups_with_domains.tsv"),

        # ── AlienIndex ────────────────────────────────────────────────────────
        #os.path.join(ALIEN_OUTDIR, "alien_summary.tsv"),
        #os.path.join(ALIEN_OUTDIR, "alien_ipr_counts.tsv"),
        # Per-sample annotated alien tables (pulls in run_diamond -> run_alien
        # -> alien_add_annotations for every sample that passed BUSCO filtering)
        lambda wc: expand(
            os.path.join(ALIEN_OUTDIR, "{sample}", "{sample}_alien_ipr.tsv"),
            sample=get_filtered_samples(wc),
        ),

        # ── Alien sum stats + neighbor test (needs coordinates) ──────────────
        expand(
            os.path.join(ALIEN_STATS_OUTDIR, "{group}", "{group}_sig_alien_domains.tsv"),
            group=ALIEN_STATS_GROUPS if COORDS_ENABLED else [],
        ),
        [os.path.join(ALIEN_STATS_OUTDIR, "sig_alien_domains.tsv")] if COORDS_ENABLED else [],

        # ── Contig contamination QC + removal (contig_qc_groups only) ────────
        [os.path.join(CONTIG_QC_OUTDIR, "pct_contamination.tsv"),
         os.path.join(CLEAN_INTERPRO_DIR, "clean_interpro_coverage.tsv"),
         os.path.join(CLEAN_ALIEN_DIR, "clean_alien_coverage.tsv")] if CONTIG_QC_ENABLED else [],

        # ── Plots (each in its tool's plots/ folder; main PDFs copied here) ──
        PLOT_FILES,



############################################################################
# Rule: gene_prediction
# Scripts: 
#        - scripts/gene_prediction/braker.sh
#        - scripts/gene_prediction/metaeuk.sh
#        - scripts/gene_prediction/reduce_metaeuk_faa_name.py
# Goal: to convert FNA fasta files to FAA files if needed and move those new
#    FAA files to PROTEIN_DIR
# Produces: 
#    - {sample}.faa in PROTEIN_DIR
# Notes: 
#        - If scripts/braker.sh exits non-zero, calls scripts/metaeuk.sh
#        - If metaeuk.sh is called so is reduce_metaeuk_faa_name.py
#                - Raw MetaEuk headers are long pipe-delimited strings; 
#                this script keeps only the first 4 fields 
#                (e.g. contig|start|end|strand) which downstream tools 
#                (InterProScan, kofamscan) handle correctly.
############################################################################
rule gene_prediction:
    input:
        genome = os.path.join(GENOME_DIR, "{sample}.fna"),
        bprot   = rp(config["braker_protein_db"]),
        mprot = rp(config["meta_protein_db"])
    output:
        done = os.path.join(GP_OUTDIR, "{sample}", "gene_prediction.done"),
        merged_faa = os.path.join(PROTEIN_DIR, "{sample}.faa"),
    wildcard_constraints:
        # only .fna samples without reusable BRAKER/MetaEuk outputs
        sample = _sample_regex(GP_RUN_SAMPLES),
    params:
        braker_outdir  = os.path.join(GP_OUTDIR, "{sample}", "braker"),
        metaeuk_outdir = os.path.join(GP_OUTDIR, "{sample}", "metaeuk"),
        braker_sif     = rp(config["braker_sif"]),
        metaeuk_sif    = rp(config["metaeuk_sif"]),
        braker_species = config.get("species", ""),
        min_contig     = config.get("min_contig", 10000),
    threads: config.get("threads", 4)

    log:
        os.path.join(GP_OUTDIR, "{sample}", "logs", "gene_prediction.log"),
    conda:
        "envs/biopython.yaml"
    shell:
        r"""
        set -euo pipefail
        exec > >(tee -a {log}) 2>&1
        mkdir -p "$(dirname {log})"

        BRAKER_OK=false
        BRAKER_FAA="{params.braker_outdir}/Augustus/augustus.hints.aa"

        echo "[$(date)] Attempting BRAKER3 for {wildcards.sample}"

        bash scripts/gene_prediction/braker.sh \
            "{input.genome}" \
            "{params.braker_outdir}" \
            "{params.braker_sif}" \
            "{input.bprot}" \
            "{params.braker_species}" \
            "{params.min_contig}" \
            && BRAKER_OK=true \
            || echo "[$(date)] BRAKER3 exited non-zero — will check output before deciding"

        # braker.sh may swallow braker.pl's internal exit
        # code (as seen with the --useexisting / species-dir-exists error).
        # Even if the exit code looked clean, confirm the expected output exists.
        if $BRAKER_OK; then
            if [ ! -s "${{BRAKER_FAA}}" ]; then
                echo "[$(date)] BRAKER3 exited 0 but augustus.hints.aa is missing or empty — treating as failure"
                BRAKER_OK=false
            fi
        else
            # Non-zero exit: also check whether output somehow exists anyway
            # (e.g. a partial run that still produced usable proteins)
            if [ -s "${{BRAKER_FAA}}" ]; then
                echo "[$(date)] BRAKER3 exited non-zero but augustus.hints.aa exists — salvaging output"
                BRAKER_OK=true
            fi
        fi

        if $BRAKER_OK; then
            echo "[$(date)] BRAKER3 succeeded for {wildcards.sample}"
            FAA_SRC="${{BRAKER_FAA}}"
            echo "tool=braker" > {output.done}
        else
            echo "[$(date)] BRAKER3 failed for {wildcards.sample} — falling back to MetaEuk"
            echo "[$(date)] Attempting MetaEuk for {wildcards.sample}"

            bash scripts/gene_prediction/metaeuk.sh \
                "{input.genome}" \
                "{params.metaeuk_outdir}" \
                "{params.metaeuk_sif}" \
                "{input.mprot}"

            echo "[$(date)] MetaEuk succeeded for {wildcards.sample}"

            METAEUK_RAW="{params.metaeuk_outdir}/metaeuk_out.fas"
            METAEUK_REDUCED="{params.metaeuk_outdir}/metaeuk_out_reduced.fas"

            echo "[$(date)] Reducing MetaEuk header names for {wildcards.sample}"
            python3 scripts/gene_prediction/reduce_metaeuk_faa_name.py "${{METAEUK_RAW}}" \
                > "${{METAEUK_REDUCED}}"

            FAA_SRC="${{METAEUK_REDUCED}}"
            echo "tool=metaeuk" > {output.done}
        fi

        echo "[$(date)] Copying ${{FAA_SRC}} → {output.merged_faa}"
        mkdir -p "{PROTEIN_DIR}"
        cp "${{FAA_SRC}}" "{output.merged_faa}"
        echo "[$(date)] Done — {wildcards.sample}.faa is in {PROTEIN_DIR}"
        exec 1>&- 2>&-
        wait
        """


############################################################################
# Rule: import_gene_prediction
# Script:
#   - scripts/gene_prediction/reduce_metaeuk_faa_name.py (MetaEuk only)
# Goal: stand in for gene_prediction for .fna samples whose BRAKER or MetaEuk
#   output was found via existing_outputs.braker / existing_outputs.metaeuk.
#   Produces the same outputs, so everything downstream is unchanged.
# Produces:
#   - {sample}.faa in PROTEIN_DIR
#   - gene_prediction.done (tool=braker|metaeuk, read by predicted_coordinates)
############################################################################
rule import_gene_prediction:
    input:
        faa = lambda wc: GP_EXISTING[wc.sample]["faa"],
    output:
        done       = os.path.join(GP_OUTDIR, "{sample}", "gene_prediction.done"),
        merged_faa = os.path.join(PROTEIN_DIR, "{sample}.faa"),
    wildcard_constraints:
        sample = _sample_regex(list(GP_EXISTING)),
    params:
        tool = lambda wc: GP_EXISTING[wc.sample]["tool"],
    threads: 1
    log:
        os.path.join(GP_OUTDIR, "{sample}", "logs", "import_gene_prediction.log"),
    conda:
        "envs/biopython.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname {output.merged_faa})"
        if [ "{params.tool}" = "metaeuk" ]; then
            python3 scripts/gene_prediction/reduce_metaeuk_faa_name.py "{input.faa}" \
                > "{output.merged_faa}"
        else
            cp "{input.faa}" "{output.merged_faa}"
        fi
        echo "tool={params.tool}"   >  {output.done}
        echo "source={input.faa}"  >> {output.done}
        echo "[$(date)] {wildcards.sample}: reused {params.tool} proteins from {input.faa}" > {log}
        """


############################################################################
# Rules: predicted_coordinates / provided_coordinates
# Goal: give every sample one coordinate file at COORDS(sample)
#       ({outdir}/comparative_genomics/alien/coordinates/{sample}.coords) for downstream rules.
#   - predicted_coordinates: samples with a .fna. Reads tool= from
#     gene_prediction.done and copies that predictor's annotation
#     (BRAKER Augustus/augustus.hints.gtf, or MetaEuk metaeuk_out.gff).
#     Kept separate from gene_prediction so adding it does not rerun BRAKER.
#     It also saves a copy as <sample>.gtf (BRAKER) in the first gtf_dir or
#     <sample>.gff (MetaEuk) in the first gff_dir, so a later run that only
#     has the .faa finds it as a provided file (save_predicted_coords: true).
#     An existing file there with different contents is never overwritten;
#     the log says so instead.
#   - provided_coordinates: all other samples; copies the file found in
#     gtf_dir / gff_dir (missing files already errored at parse time).
# Use in a downstream rule:
#     coords = lambda wc: COORDS(wc.sample),
############################################################################
if COORDS_ENABLED:

    rule predicted_coordinates:
        input:
            done = os.path.join(GP_OUTDIR, "{sample}", "gene_prediction.done"),
        output:
            coords = os.path.join(COORD_DIR, "{sample}.coords"),
        wildcard_constraints:
            sample = _sample_regex(FNA_SAMPLES),
        params:
            # existing_outputs.braker / .metaeuk file if reused, else gp_outdir's
            braker_gtf  = lambda wc: GP_FILE(wc.sample, "braker",  "coords"),
            metaeuk_gff = lambda wc: GP_FILE(wc.sample, "metaeuk", "coords"),
            # where to save a copy for later runs ("" = don't save)
            save_gtf = lambda wc: (os.path.join(GTF_DIRS[0], f"{wc.sample}.gtf")
                                   if SAVE_PREDICTED_COORDS and GTF_DIRS else ""),
            save_gff = lambda wc: (os.path.join(GFF_DIRS[0], f"{wc.sample}.gff")
                                   if SAVE_PREDICTED_COORDS and GFF_DIRS else ""),
        threads: 1
        log:
            os.path.join(COORD_DIR, "logs", "{sample}_coordinates.log"),
        shell:
            r"""
            set -euo pipefail
            TOOL=$(sed -n 's/^tool=//p' "{input.done}")
            case "$TOOL" in
                braker)  SRC="{params.braker_gtf}" ;;
                metaeuk) SRC="{params.metaeuk_gff}" ;;
                *) echo "ERROR: no tool= line in {input.done}" > {log}; exit 1 ;;
            esac
            if [ ! -s "$SRC" ]; then
                echo "ERROR: $TOOL ran for {wildcards.sample} but $SRC is missing or empty" > {log}
                exit 1
            fi
            cp "$SRC" "{output.coords}"
            echo "[$(date)] {wildcards.sample}: copied $TOOL coordinates from $SRC" > {log}

            # save a copy in gtf_dir (BRAKER) or gff_dir (MetaEuk)
            case "$TOOL" in
                braker)  SAVE="{params.save_gtf}"; OTHER="{params.save_gff}" ;;
                metaeuk) SAVE="{params.save_gff}"; OTHER="{params.save_gtf}" ;;
            esac
            if [ -n "$SAVE" ]; then
                if [ ! -e "$SAVE" ]; then
                    mkdir -p "$(dirname "$SAVE")"
                    cp "$SRC" "$SAVE"
                    echo "[$(date)] saved a copy to $SAVE" >> {log}
                elif cmp -s "$SRC" "$SAVE"; then
                    echo "[$(date)] $SAVE already up to date" >> {log}
                else
                    echo "WARNING: $SAVE exists and differs from $SRC; not overwritten" >> {log}
                fi
                if [ -n "$OTHER" ] && [ -e "$OTHER" ]; then
                    echo "WARNING: $OTHER also exists (from the other predictor?)." \
                         "gtf_dir is searched first, so remove whichever one doesn't" \
                         "match {wildcards.sample}.faa" >> {log}
                fi
            fi
            """

    rule provided_coordinates:
        input:
            src = lambda wc: PROVIDED_COORDS[wc.sample],
        output:
            coords = os.path.join(COORD_DIR, "{sample}.coords"),
        wildcard_constraints:
            sample = _sample_regex(list(PROVIDED_COORDS)),
        threads: 1
        log:
            os.path.join(COORD_DIR, "logs", "{sample}_coordinates.log"),
        shell:
            r"""
            cp "{input.src}" "{output.coords}"
            echo "[$(date)] {wildcards.sample}: copied provided coordinates from {input.src}" > {log}
            """


############################################################################
# Rule: proteome_completeness
# Script: 
#    - scripts/data_cleaning/busco.sh
# Goal: to filter out low quality proteomes
# Produces: 
#   - short_summary.specific.{sample}.txt file for each sample
############################################################################
rule proteome_completeness:
    input:
        proteome = os.path.join(PROTEIN_DIR, "{sample}.faa"),
        lineage  = rp(config["busco_lineage"])
    output:
        summary = os.path.join(rp(config["busco_outdir"]), "{sample}", "short_summary.specific.{sample}.txt"),
        done    = os.path.join(BUSCO_OUTDIR, "done", "{sample}_proteome_completeness.done"),
    wildcard_constraints:
        sample = run_constraint("busco"),
    params:
        busco_outdir = os.path.join(rp(config["busco_outdir"]), "{sample}"),
        busco_sif    = rp(config["busco_sif"]),
        busco_bind   = rp(config["busco_bind"]),
    threads: config.get("threads", 4)
    log:
        os.path.join(BUSCO_OUTDIR, "{sample}", "logs", "proteome_completeness.log"),
    shell:
        r"""
        set -euo pipefail
        exec > >(tee -a {log}) 2>&1
        mkdir -p "$(dirname {log})"
        echo "[$(date)] Attempting BUSCO for {wildcards.sample}"

        bash scripts/data_cleaning/busco.sh \
            "{input.proteome}" \
            "{params.busco_outdir}" \
            "{params.busco_bind}" \
            "{params.busco_sif}" \
            "{input.lineage}"

        cp {params.busco_outdir}/{wildcards.sample}/short_summary.specific.*.{wildcards.sample}.txt \
        {output.summary}

        echo "[$(date)] BUSCO completed for {wildcards.sample}"
        echo "done" > {output.done}
        exec 1>&- 2>&-
        wait

        """


############################################################################
# Rule: filter_proteomes  (aggregate — runs once, after all BUSCOs finish)
# Scripts:
#   - scripts/data_cleaning/sum_busco.sh
#   - scripts/data_cleaning/filter_busco.py
# Goal: combines all short_summary.specific.{sample}.txt files for each 
# sample into a combined tsv, then filter proteomes in study based on 
# relative completeness 
# Produces: 
#   - busco_summary.tsv
# Notes: 
#   - Filters out samples whose %_complete is an outlier on the low end,
#    defined as below Q1 - 1.5 * IQR (the standard Tukey fence).
#   - Removed FAAs are moved to a quarantine folder rather than deleted so
#    you can inspect them.
############################################################################
checkpoint filter_proteomes:
    input:
        summaries = [BUSCO_SUMMARY(s) for s in SAMPLES],
    output:
        tsv     = os.path.join(BUSCO_OUTDIR, "busco_summary.tsv"),
        kept    = os.path.join(BUSCO_OUTDIR, "kept_samples.txt"),
        removed = os.path.join(BUSCO_OUTDIR, "removed_samples.txt"),
    params:
        protein_dir    = PROTEIN_DIR,
        quarantine_dir = os.path.join(PROTEIN_DIR, "low_completeness"),
        min_complete   = config.get("busco_min_complete", 10),
    threads: 1
    log:
        os.path.join(BUSCO_OUTDIR, "logs", "filter_proteomes.log"),
    shell:
        r"""
        set -euo pipefail
        exec > >(tee -a {log}) 2>&1
        mkdir -p "$(dirname {log})"

        echo "[$(date)] Summarising BUSCO results"
        bash scripts/data_cleaning/sum_busco.sh {input.summaries} > {output.tsv}

        echo "[$(date)] Filtering proteomes by completeness (floor + IQR method)"
        python3 scripts/data_cleaning/filter_busco.py \
            "{output.tsv}" \
            "{params.protein_dir}" \
            "{params.quarantine_dir}" \
            "{output.kept}" \
            "{output.removed}" \
            "{params.min_complete}"

        echo "[$(date)] filter_proteomes done"
        exec 1>&- 2>&-
        wait
        """
############################################################################
# Rule: filter_short_seqs
# Goal: Remove sequences shorter than min_seq_len (default 50 aa) from each
#   filtered proteome before annotation. Short peptides cause spurious hits
#   in InterProScan, KofamScan, dbCAN, and DIAMOND.
# Produces:
#   - {filtered_faa_dir}/{sample}.faa
############################################################################
rule filter_short_seqs:
    input:
        proteome = os.path.join(PROTEIN_DIR, "{sample}.faa"),
        kept     = os.path.join(BUSCO_OUTDIR, "kept_samples.txt"),  # ensures checkpoint has run
    output:
        proteome = os.path.join(FILTERED_FAA_DIR, "{sample}.faa"),
    params:
        min_len = config.get("min_seq_len", 50),
    threads: 1
    log:
        os.path.join(OUTDIR, "data_cleaning", "filter_short_seqs", "logs", "{sample}.log"),
    conda:
        "envs/biopython.yaml"
    shell:
        r"""
        set -euo pipefail
        exec > >(tee -a {log}) 2>&1
        mkdir -p "$(dirname {log})"
        mkdir -p "{FILTERED_FAA_DIR}"

        echo "[$(date)] Filtering sequences shorter than {params.min_len} aa for {wildcards.sample}"

        seqkit seq -m {params.min_len} "{input.proteome}" > "{output.proteome}"

        BEFORE=$(grep -c "^>" "{input.proteome}" || true)
        AFTER=$(grep -c "^>" "{output.proteome}" || true)
        echo "[$(date)] {wildcards.sample}: $BEFORE sequences in, $AFTER sequences out"
        """

############################################################################
# Grouping key: get_taxonomy + add_clustering rules
# Scripts: 
#   - scripts/data_clustering/ncbi_taxonomy.py
#   - scripts/data_clustering/add_clustering.py
# Goal: create a clustering key that links sample id, species taxonomy, and
# aerotolerance and host association labels
# Produces (only when provided_grouping_key is empty):
#   - {cluster_outdir}/taxonomy_raw.tsv
#   - {cluster_outdir}/grouping_key.tsv
#
#   provided_grouping_key: ""            run get_taxonomy + add_clustering
#   provided_grouping_key: "path/to/file" these rules are not defined;
#                                           downstream rules read that file
#                                           (if the file is missing, falls
#                                           back to building it)
#
############################################################################
if not USE_PROVIDED_KEY:

    # -----------------------------------------------------------------
    # Rule: get_taxonomy
    # Script: scripts/data_clustering/ncbi_taxonomy.py
    # Goal: Get lineage information (genus → clade) from given species
    # list
    # Produces: taxonomy_raw.tsv
    # -----------------------------------------------------------------
    rule get_taxonomy:
        input:
            species = rp(config["species_list"]),
        output:
            tsv = TAXONOMY_RAW,
        params:
            sqlite_taxa = rp(config["sqlite_taxa"]),
        log:
            os.path.join(OUTDIR, "logs", "get_taxonomy.log"),
        conda:
            "envs/ete3.yaml"
        shell:
            r"""
            set -euo pipefail
            exec > >(tee -a {log}) 2>&1

            echo "[$(date)] Fetching NCBI taxonomy for {input.species}"

            python3 scripts/data_clustering/ncbi_taxonomy.py \
                "{input.species}" \
                "{params.sqlite_taxa}" \
                > "{output.tsv}"

            echo "[$(date)] get_taxonomy done — $(wc -l < {output.tsv}) rows written"
            exec 1>&- 2>&-
            wait
            """

    # -----------------------------------------------------------------
    # Rule: add_clustering
    # Script: scripts/data_clustering/add_clustering.py
    # Goal: annotate raw taxonomy TSV with: 
    #   host_association : HA (host-associated) or FL (free-living)
    #   aerotolerance    : aerobic or anaerobic
    #   sample_id        : matched from sample_key.tsv
    # Produces: final grouping_key.tsv used for downstream analyses.
    # -----------------------------------------------------------------
    rule add_clustering:
        input:
            tsv        = TAXONOMY_RAW,
            ha         = rp(config["HA_list"]),
            aerobic    = rp(config["aerobic_list"]),
            sample_key = rp(config["sample_key"]),
        output:
            tsv = GROUPING_KEY,
        log:
            os.path.join(OUTDIR, "logs", "add_clustering.log"),
        shell:
            r"""
            set -euo pipefail
            exec > >(tee -a {log}) 2>&1

            echo "[$(date)] Adding host_association, aerotolerance, and sample_id columns"

            python3 scripts/data_clustering/add_clustering.py \
                "{input.tsv}" \
                "{input.ha}" \
                "{input.aerobic}" \
                "{input.sample_key}" \
                "{output.tsv}"

            echo "[$(date)] add_clustering done"
            exec 1>&- 2>&-
            wait
            """

############################################################################
# Rule: run_kofamscan 
# Script: 
#   - scripts/gene_annotation/kofam/kofam.sh
# Goal: run kofamscan on each proteome
# Produces: 
#    - "{sample}_ko_annotations.tsv"
############################################################################
rule run_kofamscan:
    input:
        proteome = os.path.join(FILTERED_FAA_DIR, "{sample}.faa"),

    output:
        annotations = os.path.join(rp(config["kofam_outdir"]), "{sample}", "{sample}_ko_annotations.tsv"),
        done        = os.path.join(KOFAM_OUTDIR, "{sample}", "run_kofamscan.done"),
    wildcard_constraints:
        sample = run_constraint("kofamscan"),
    params:
        kofam_outdir = os.path.join(rp(config["kofam_outdir"]), "{sample}"),
        kofam_list  = rp(config["kofam_list"]),
        kofam_sif    = rp(config["kofam_sif"]),
        kofam_profiles   = rp(config["kofam_profiles"]),
    threads: config.get("threads", 4)

    log:
        os.path.join(KOFAM_OUTDIR, "{sample}", "logs", "run_kofamscan.log"),
    shell:
        r"""
        set -euo pipefail
        exec > >(tee -a {log}) 2>&1
        mkdir -p "$(dirname {log})"

        echo "[$(date)] Running KofamScan for {wildcards.sample}"

        bash scripts/gene_annotation/kofam/kofam.sh \
            "{input.proteome}" \
            "{params.kofam_outdir}" \
            "{params.kofam_sif}" \
            "{params.kofam_profiles}" \
            "{params.kofam_list}"
        
        echo "[$(date)] KofamScan completed for {wildcards.sample}"
        echo "done" > {output.done}
        exec 1>&- 2>&-
        wait
        """


############################################################################
# Rule: summarize_kofamscan 
# Script: 
#   - scripts/gene_annotation/kofam/kofam_summary.py
# Goal: Summarize all samples kofamscan output into one summary table
# Produces: 
#   - kofam_summary.tsv
# Note: 
#   - aggregate — runs once, after all samples finish
############################################################################
rule summarize_kofamscan:
    input:
        annotations = lambda wc: [KOFAM_ANNOT(s) for s in get_filtered_samples(wc)],
        kegg_pathway_ids           = rp(config["kegg_pathway_ids"]),
        kegg_orth_and_pathway_corr = rp(config["kegg_orth_and_pathway_corr"]),
    output:
        summary = os.path.join(KOFAM_OUTDIR, "kofam_summary.tsv"),
        done    = os.path.join(KOFAM_OUTDIR, "done", "summarize_kofamscan.done"),
    threads: 1
    log:
        os.path.join(KOFAM_OUTDIR, "logs", "summarize_kofamscan.log"),
    shell:
        r"""
        set -euo pipefail
        exec > >(tee -a {log}) 2>&1
        mkdir -p "$(dirname {log})"

        echo "[$(date)] Summarizing KofamScan outputs"

        # Write one annotation file path per line for kofam_summary.py
        FILE_LIST=$(mktemp)
        trap "rm -f $FILE_LIST" EXIT
        printf '%s\n' {input.annotations} > "$FILE_LIST"

        python3 scripts/gene_annotation/kofam/kofam_summary.py \
            "{input.kegg_pathway_ids}" \
            "{input.kegg_orth_and_pathway_corr}" \
            "$FILE_LIST" \
            > "{output.summary}"

        echo "[$(date)] summarize_kofamscan done"
        echo "done" > {output.done}
        exec 1>&- 2>&-
        wait
        """




############################################################################
# Rule: pathway_summary_stats
# Script: 
#   - scripts/gene_annotation/kofam/pathways_summary_stats.py
# Goal: Joins kofam_summary.tsv with kegg_pathway_hierarchy.tsv and 
# grouping_key.tsv to compute per-pathway min/max/mean completion rates 
# for HA vs FL and aerobic vs anaerobic, with Mann-Whitney U test + BH 
# correction.
# Produces: 
#   - pathway_sumstats.tsv
# Note: 
#   - Runs after summarize_kofamscan; its output feeds pull_kofam_pathways.
############################################################################
rule pathway_summary_stats:
    input:
        kofam_summary = os.path.join(KOFAM_OUTDIR, "kofam_summary.tsv"),
        pathway_hier  = rp(config["pathway_hierarchy"]),
        grouping_key  = GROUPING_KEY,
    output:
        tsv  = os.path.join(KOFAM_OUTDIR, "pathway_sumstats.tsv"),
        done = os.path.join(KOFAM_OUTDIR, "done", "pathway_summary_stats.done"),
    params:
        alpha = config.get("stats_alpha", 0.05),
    threads: 2
    log:
        os.path.join(KOFAM_OUTDIR, "logs", "pathway_summary_stats.log"),
    conda:
        "envs/scipy.yaml"
    shell:
        r"""
        set -euo pipefail
        exec > >(tee -a {log}) 2>&1
        mkdir -p "$(dirname {log})"

        echo "[$(date)] Computing pathway group statistics"

        python3 scripts/gene_annotation/kofam/pathways_summary_stats.py \
            --kofam-summary "{input.kofam_summary}" \
            --pathway-hier  "{input.pathway_hier}" \
            --grouping-key  "{input.grouping_key}" \
            --output        "{output.tsv}" \
            --alpha         {params.alpha}

        echo "[$(date)] pathway_summary_stats done"
        echo "done" > {output.done}
        exec 1>&- 2>&-
        wait
        """

############################################################################
# Rule: pull_kofam_pathways
# Script: 
#   - scripts/gene_annotation/kofam/pull_pathways.sh
# Goal: Filters pathway_sumstats.tsv for three primary metabolite 
# pathway groups:
#   - Metabolism of cofactors and vitamins
#   - Amino acid metabolism
#   - Lipid metabolism
# keeping only rows where host_association_sig == "yes", sorted by MW stat 
# descending, top 10 per group. 
# Produces: 
#   - key_pathways.tsv
# Note: 
#   - An optional pathway list forces additional pathways in
#   regardless of significance (set forced_pathways: "" in config to skip).
#   - Can change to look at aerotolerance split instead of HA by changing
#   column numbers in pull_pathways.sh
############################################################################
checkpoint pull_kofam_pathways:
    input:
        summary = os.path.join(KOFAM_OUTDIR, "pathway_sumstats.tsv"),
        **({
            "forced_pathways": rp(config["forced_pathways"])
        } if config.get("forced_pathways") else {}),
    output:
        pathway_list = os.path.join(KOFAM_OUTDIR, "key_pathways.tsv"),
        done         = os.path.join(KOFAM_OUTDIR, "done", "pull_kofam_pathways.done"),
    params:
        forced = config.get("forced_pathways", ""),
    threads: 1
    log:
        os.path.join(KOFAM_OUTDIR, "logs", "pull_kofam_pathways.log"),
    shell:
        r"""
        set -euo pipefail
        exec > >(tee -a {log}) 2>&1
        mkdir -p "$(dirname {log})"

        echo "[$(date)] Pulling significant KofamScan pathways"

        FORCED="{params.forced}"

        bash scripts/gene_annotation/kofam/pull_pathways.sh \
            "{input.summary}" \
            "{output.pathway_list}" \
            $([ -n "$FORCED" ] && echo "$FORCED" || true)

        echo "[$(date)] pull_kofam_pathways done"
        echo "done" > {output.done}
        exec 1>&- 2>&-
        wait
        """

############################################################################
# Rule: assess_modules
# Scripts: 
#   - scripts/gene_annotation/kofam/KEGG_modules/module_parser.py
#   - scripts/gene_annotation/kofam/KEGG_modules/join_tsv.py
# Goal: For each module in key_pathways.tsv, pull its boolean KO 
# definition from pathway_module_ko.tsv, write its definition to a temp file, 
# run module_parser.py for every sample annotation to determine functionality 
# of that module in a given sample, then join the functionality results with 
# grouping_key.tsv
# Produces:    
#   - {module}_functionality.tsv
# Note: 
#   - per module, aggregate over all samples
############################################################################
rule assess_modules:
    input:
        pathway_module_ko = rp(config["pathway_module_ko"]),
        key_pathways      = os.path.join(KOFAM_OUTDIR, "key_pathways.tsv"),
        grouping_key      = GROUPING_KEY,
        annotations       = lambda wc: [KOFAM_ANNOT(s) for s in get_filtered_samples(wc)],
    output:
        tsv  = os.path.join(KOFAM_OUTDIR, "module_results", "{module}_functionality.tsv"),
        done = os.path.join(KOFAM_OUTDIR, "done", "{module}_assess_modules.done"),
    threads: 1
    log:
        os.path.join(KOFAM_OUTDIR, "logs", "{module}_assess_modules.log"),
    shell:
        r"""
        set -euo pipefail
        exec > >(tee -a {log}) 2>&1
        mkdir -p "$(dirname {log})"

        echo "[$(date)] Assessing module {wildcards.module} for all samples"

        mkdir -p "$(dirname {output.tsv})"

        # Extract the boolean definition for this module from col 5 of pathway_module_ko.tsv
        # (col 3 = module_id, col 5 = module_definition)
        MODULE_DEF=$(awk -F'\t' -v mod="{wildcards.module}" '$3 == mod {{print $5; exit}}' "{input.pathway_module_ko}")

        if [ -z "$MODULE_DEF" ]; then
            echo "ERROR: {wildcards.module} not found in {input.pathway_module_ko}"
            exit 1
        fi

        echo "Definition: $MODULE_DEF"

        # Write definition to a temp file for module_parser.py
        TMP_DEF=$(mktemp)
        TMP_FUNC=$(mktemp)
        trap "rm -f $TMP_DEF $TMP_FUNC" EXIT
        echo "$MODULE_DEF" > "$TMP_DEF"

        # Write functionality header to temp file
        echo -e "sample_id\tfunctional\tmissing_kos\tpresent_kos" > "$TMP_FUNC"

        # Run module_parser.py for each sample and append one row per sample
        for annotation in {input.annotations}; do
            sample=$(basename "$annotation" _ko_annotations.tsv)
            echo "  Processing $sample..."
            result=$(python3 scripts/gene_annotation/kofam/KEGG_modules/module_parser.py -1 "$annotation" -2 "$TMP_DEF")
            echo -e "$sample\t$result" >> "$TMP_FUNC"
        done

        # Left-join functionality results with grouping_key.tsv on sample_id
        echo "[$(date)] Joining with grouping_key.tsv..."
        python3 scripts/gene_annotation/kofam/KEGG_modules/join_tsv.py \
            "$TMP_FUNC" \
            "{input.grouping_key}" \
            "sample_id" \
            "sample_id" \
            "{output.tsv}"

        echo "[$(date)] Done — $(wc -l < {output.tsv}) rows in {output.tsv}"
        echo "done" > {output.done}
        exec 1>&- 2>&-
        wait
        """

############################################################################
# Rule: module_stats  (per lineage, like interpro_sum_stats / dbcan_stats)
# Script:
#   - scripts/gene_annotation/kofam/KEGG_modules/module_stats.py
# Goal: within one lineage (module_groups, default interpro_groups), does
#   module functionality differ between the labels of module_compare_col
#   (default HA vs FL)? Fisher's exact test, BH FDR across modules.
#   Module set (option B): every module in the module_pathway_groups
#   pathway categories (+ forced_pathways) — not filtered by the pooled
#   pathway test.
# Produces:
#   - module_stats/{group}_module_stats.tsv
############################################################################
rule module_stats:
    input:
        module_files      = expand(
            os.path.join(KOFAM_OUTDIR, "module_results", "{module}_functionality.tsv"),
            module=LINEAGE_MODULES,
        ),
        pathway_module_ko = rp(config["pathway_module_ko"]),
    output:
        tsv = os.path.join(MODULE_STATS_OUTDIR, "{group}_module_stats.tsv"),
    wildcard_constraints:
        group = _sample_regex(MODULE_GROUPS),
    params:
        subset_col  = lambda wc: MODULE_GROUP_COL_MAP[wc.group],
        compare_col = MODULE_COMPARE_COL,
        alpha       = config.get("stats_alpha", 0.05),
        top_kos     = config.get("top_kos", 5),
    threads: 1
    log:
        os.path.join(KOFAM_OUTDIR, "logs", "{group}_module_stats.log"),
    conda:
        "envs/scipy.yaml"
    shell:
        r"""
        python3 scripts/gene_annotation/kofam/KEGG_modules/module_stats.py \
            --module-files {input.module_files} \
            --pathway-module-ko "{input.pathway_module_ko}" \
            --subset-col    "{params.subset_col}" \
            --subset-value  "{wildcards.group}" \
            --grouping-cols "{params.compare_col}" \
            --alpha   {params.alpha} \
            --top-kos {params.top_kos} \
            --output  "{output.tsv}" 2> {log}
        """


############################################################################
# Rule: merge_module_stats
# Script:
#   - scripts/gene_annotation/kofam/KEGG_modules/merge_module_stats.py
# Goal: every lineage's module results side by side, with n_lineages_sig.
# Produces:
#   - module_stats/all_lineages_module_stats.tsv
############################################################################
rule merge_module_stats:
    input:
        expand(os.path.join(MODULE_STATS_OUTDIR, "{group}_module_stats.tsv"), group=MODULE_GROUPS),
    output:
        tsv = os.path.join(MODULE_STATS_OUTDIR, "all_lineages_module_stats.tsv"),
    params:
        labels = " ".join(MODULE_GROUPS),
    threads: 1
    log:
        os.path.join(KOFAM_OUTDIR, "logs", "merge_module_stats.log"),
    shell:
        r"""
        python3 scripts/gene_annotation/kofam/KEGG_modules/merge_module_stats.py \
            --inputs {input} \
            --labels {params.labels} \
            --output "{output.tsv}" 2> {log}
        """


############################################################################
# Rule: lifestyle_module_stats  (pooled across lineages)
# Script:
#   - scripts/gene_annotation/kofam/KEGG_modules/lifestyle_module_stats.py
# Goal: separate oxygen-driven from host-driven module losses: Fisher's
#   exact tests HA vs FL, aerobic vs anaerobic, and FL anaerobic vs HA
#   anaerobic, BH FDR across modules for each test.
#   Module set (option A): modules of key_pathways.tsv (pooled HA vs FL
#   pathway selection, pull_kofam_pathways checkpoint).
# Produces (in lifestyle_stats/, prefixed by lifestyle_prefix):
#   - {prefix}_all_modules.tsv, _summary.tsv, _o2_driven.tsv,
#     _gut_specific.tsv, _gut_gains.tsv
############################################################################
LIFESTYLE_SUFFIXES = ["all_modules", "summary", "o2_driven", "gut_specific", "gut_gains"]

rule lifestyle_module_stats:
    input:
        module_files      = lambda wc: expand(
            os.path.join(KOFAM_OUTDIR, "module_results", "{module}_functionality.tsv"),
            module=get_modules(wc),
        ),
        pathway_module_ko = rp(config["pathway_module_ko"]),
        grouping_key      = GROUPING_KEY,
        relabel           = [rp(config["lifestyle_relabel"])] if config.get("lifestyle_relabel") else [],
    output:
        [os.path.join(LIFESTYLE_OUTDIR, f"{LIFESTYLE_PREFIX}_{x}.tsv") for x in LIFESTYLE_SUFFIXES],
    params:
        outdir  = LIFESTYLE_OUTDIR,
        prefix  = LIFESTYLE_PREFIX,
        relabel = lambda wc, input: f'--relabel "{input.relabel[0]}"' if input.relabel else "",
        # e.g. --exclude "phylum=Ciliophora"  (empty if not set)
        filters = " ".join(
            [f'--{flag} ' + " ".join(f'"{x}"' for x in vals)
             for flag, vals in (("exclude", config.get("lifestyle_exclude") or []),
                                ("only",    config.get("lifestyle_only") or []))
             if vals]),
        alpha   = config.get("stats_alpha", 0.05),
        top_kos = config.get("top_kos", 5),
    threads: 1
    log:
        os.path.join(KOFAM_OUTDIR, "logs", "lifestyle_module_stats.log"),
    conda:
        "envs/scipy.yaml"
    shell:
        r"""
        set -euo pipefail
        MODULE_FILES="{input.module_files}"
        if [ -z "$MODULE_FILES" ]; then
            # no key-pathway modules: write empty outputs
            mkdir -p "{params.outdir}"
            for f in {output}; do : > "$f"; done
            echo "[$(date)] no key-pathway modules — empty outputs" > {log}
            exit 0
        fi
        python3 scripts/gene_annotation/kofam/KEGG_modules/lifestyle_module_stats.py \
            --module-files $MODULE_FILES \
            --pathway-module-ko "{input.pathway_module_ko}" \
            --grouping-key "{input.grouping_key}" \
            {params.relabel} \
            {params.filters} \
            --outdir  "{params.outdir}" \
            --prefix  "{params.prefix}" \
            --alpha   {params.alpha} \
            --top-kos {params.top_kos} 2> {log}
        """

############################################################################
# Rule: run_interproscan 
# Script:   
#   - scripts/gene_annotation/interproscan/interproscan.sh
# Goal: 
#   - Run interproscan for gene annotation on each sample
# Produces: 
#   - {sample}_interproscan.tsv
############################################################################
rule run_interproscan:
    input:
        proteome = os.path.join(FILTERED_FAA_DIR, "{sample}.faa"),
    output:
        annotations = os.path.join(rp(config["interproscan_outdir"]), "{sample}", "{sample}_interproscan.tsv"),
        done        = os.path.join(INTERPRO_OUTDIR, "{sample}", "run_interproscan.done"),
    wildcard_constraints:
        sample = run_constraint("interproscan"),
    params:
        interproscan_outdir = os.path.join(rp(config["interproscan_outdir"]), "{sample}"),
        interpro    = rp(config["interpro"]),
        tmp_dir     = rp(config["interpro_tmp_dir"]),
    threads: 8   # matches cpus_per_task in profiles/slurm/config.yaml run_interproscan
    log:
        os.path.join(INTERPRO_OUTDIR, "{sample}", "logs", "run_interproscan.log"),
    conda:
        "envs/interproscan.yaml"
    shell:
        r"""
        set -euo pipefail
        exec > >(tee -a {log}) 2>&1
        mkdir -p "$(dirname {log})"

        echo "[$(date)] Running Interproscan for {wildcards.sample}"

        bash scripts/gene_annotation/interproscan/interproscan.sh \
            "{input.proteome}" \
            "{params.interproscan_outdir}" \
            "{params.interpro}" \
            "{threads}" \
            "{params.tmp_dir}"

        echo "[$(date)] Interproscan completed for {wildcards.sample}"
        echo "done" > {output.done}
        exec 1>&- 2>&-
        wait
        """
    
############################################################################
# Rule: clean_interproscan 
# Script: 
#   - scripts/gene_annotation/interproscan/clean_interpro.py
# Goal: To reduce redundancy in interproscan outputs 
# Produces: 
#   - {sample}_interprosum.tsv
############################################################################
rule clean_interproscan:
    input:
        proteome = os.path.join(FILTERED_FAA_DIR, "{sample}.faa"),
        annotations = lambda wc: INTERPRO_RAW(wc.sample),
    output:
        annotations = os.path.join(rp(config["interproscan_outdir"]), "{sample}", "{sample}_interprosum.tsv"),
        done        = os.path.join(INTERPRO_OUTDIR, "{sample}", "clean_interproscan.done"),
    params:
        interproscan_outdir = os.path.join(rp(config["interproscan_outdir"]), "{sample}"),
        interpro    = rp(config["interpro"]),
    threads: 1
    log:
        os.path.join(INTERPRO_OUTDIR, "{sample}", "logs", "clean_interproscan.log"),
    conda:
        "envs/biopython.yaml"
    shell:
        r"""
        set -euo pipefail
        exec > >(tee -a {log}) 2>&1
        mkdir -p "$(dirname {log})"

        echo "[$(date)] Cleaning Interproscan for {wildcards.sample}"

        python3 scripts/gene_annotation/interproscan/clean_interpro.py \
            "{input.proteome}" \
            "{input.annotations}" \
            > "{output.annotations}" 
        
        echo "[$(date)] Interproscan Cleaning completed for {wildcards.sample}"
        echo "done" > {output.done}
        exec 1>&- 2>&-
        wait
        """

############################################################################
# Rule: summarize_interproscan
# Script: 
#    - scripts/gene_annotation/interproscan/interpro_summary.py
# Goal: 
#   - Combine per-species interproscan summary tsvs into one
#   multi-species table, annotated with grouping_key.tsv
# Produces: 
#   - all_interpro_summary.tsv
# Note:
#   - aggregate — runs once all samples are done
############################################################################
rule summarize_interproscan:
    input:
        grouping_key = GROUPING_KEY,
        ipr          = rp(config["ipr_entry_list"]),
        # cleaned tables where contig QC made them (see interpro_table)
        tsv_files    = interpro_tables,
        faa_files    = lambda wc: expand(
            os.path.join(FILTERED_FAA_DIR, "{sample}.faa"),
            sample=interpro_samples(wc),
        ),
    output:
        summary = os.path.join(INTERPRO_OUTDIR, "all_interpro_summary.tsv"),
        done    = os.path.join(INTERPRO_OUTDIR, "summarize_interproscan.done"),
    threads: 1
    log:
        os.path.join(INTERPRO_OUTDIR, "logs", "summarize_interproscan.log"),
    shell:
        r"""
        set -euo pipefail
        exec > >(tee -a {log}) 2>&1
        mkdir -p "$(dirname {log})"

        echo "[$(date)] Summarizing InterProScan results"

        # Write file lists to temp files for the Python script
        TSV_LIST=$(mktemp)
        FAA_LIST=$(mktemp)
        trap "rm -f $TSV_LIST $FAA_LIST" EXIT

        printf '%s\n' {input.tsv_files} > "$TSV_LIST"
        printf '%s\n' {input.faa_files} > "$FAA_LIST"

        python3 scripts/gene_annotation/interproscan/interpro_summary.py \
            --tsv-list     "$TSV_LIST" \
            --faa-list     "$FAA_LIST" \
            --grouping-key "{input.grouping_key}" \
            --ipr          "{input.ipr}" \
            --output       "{output.summary}"

        echo "[$(date)] summarize_interproscan done"
        echo "done" > {output.done}
        exec 1>&- 2>&-
        wait
        """

############################################################################
# Rule: interpro_sum_stats  (per taxonomic group)
# Script: 
#   - scripts/gene_annotation/interproscan/interpro_sum_stats.py
# Goal: 
#   - to calculate summary statistics for each taxonomic group 
#   (config["interpro_groups"]) on host_association or aerotolerance using
# ttests and mann whitney 
# Produces: 
#   - {group}_ttest.tsv
#   - {group}_mannwhitney.tsv.
############################################################################
INTERPRO_STATS_OUTDIR = os.path.join(INTERPRO_OUTDIR, "stats")

rule interpro_sum_stats:
    input:
        summary = os.path.join(INTERPRO_OUTDIR, "all_interpro_summary.tsv"),
    output:
        ttest  = os.path.join(INTERPRO_STATS_OUTDIR, "{group}_ttest.tsv"),
        mw     = os.path.join(INTERPRO_STATS_OUTDIR, "{group}_mannwhitney.tsv"),
        done   = os.path.join(INTERPRO_OUTDIR, "{group}_interpro_sum_stats.done"),
    params:
        group_col   = lambda wc: INTERPRO_GROUP_COL_MAP.get(wc.group, "phylum"),
        compare_col = config.get("interpro_compare_col", "host_association"),
        out_prefix  = os.path.join(INTERPRO_STATS_OUTDIR, "{group}"),
    threads: 1
    log:
        os.path.join(INTERPRO_OUTDIR, "logs", "{group}_interpro_sum_stats.log"),
    conda:
        "envs/scipy.yaml"
    shell:
        r"""
        set -euo pipefail
        exec > >(tee -a {log}) 2>&1
        mkdir -p "$(dirname {log})"

        echo "[$(date)] Running InterPro stats for group '{wildcards.group}'"

        mkdir -p "{INTERPRO_STATS_OUTDIR}"

        python3 scripts/gene_annotation/interproscan/interpro_sum_stats.py \
            --input       "{input.summary}" \
            --group       "{wildcards.group}" \
            --group-col   "{params.group_col}" \
            --compare-col "{params.compare_col}" \
            --output      "{params.out_prefix}"

        echo "[$(date)] interpro_sum_stats done for '{wildcards.group}'"
        echo "done" > {output.done}
        exec 1>&- 2>&-
        wait
        """


############################################################################
# Rule: merge_interpro_stats  (aggregate — runs once all interpro_sum_stats finish)
# Script: 
#   - scripts/gene_annotation/interproscan/all_interpro_sum_stats.py
# Goal: 
#   -  Merge per-lineage stat TSVs into one wide-format table for comparison
#   across lineages
# Produces: 
#   - all_lineages_mannwhitney.tsv
# Note: 
#   - config["interpro_stat_type"] : "mannwhitney" or "ttest" (default: mannwhitney)
#   - rp(config["ipr_compare_list"])   : text file with IPR IDs to include (one per line)
############################################################################
rule merge_interpro_stats:
    input:
        stat_files = expand(
            os.path.join(INTERPRO_OUTDIR, "stats",
                         "{group}_" + config.get("interpro_stat_type", "mannwhitney") + ".tsv"),
            group=INTERPRO_GROUPS,
        ),
        ipr_list = rp(config["ipr_compare_list"]),
    output:
        summary = os.path.join(INTERPRO_OUTDIR, "stats", "all_lineages_"
                               + config.get("interpro_stat_type", "mannwhitney") + ".tsv"),
        done    = os.path.join(INTERPRO_OUTDIR, "merge_interpro_stats.done"),
    params:
        labels = ",".join(INTERPRO_GROUPS),
    threads: 1
    log:
        os.path.join(INTERPRO_OUTDIR, "logs", "merge_interpro_stats.log"),
    shell:
        r"""
        set -euo pipefail
        exec > >(tee -a {log}) 2>&1
        mkdir -p "$(dirname {log})"

        echo "[$(date)] Merging per-lineage InterPro stats"

        TSV_LIST=$(mktemp)
        trap "rm -f $TSV_LIST" EXIT

        printf '%s\n' {input.stat_files} > "$TSV_LIST"

        python3 scripts/gene_annotation/interproscan/all_interpro_sum_stats.py \
            --tsv_list "$TSV_LIST" \
            --ipr_list "{input.ipr_list}" \
            --labels   "{params.labels}" \
            --output   "{output.summary}"

        echo "[$(date)] merge_interpro_stats done"
        echo "done" > {output.done}
        exec 1>&- 2>&-
        wait
        """
############################################################################
# Rule: run_dbcan
# Script: 
#   - scripts/gene_annotation/dbcan/dbcan.sh
# Goal: to annoate CAZyme families, and integrates Cazyme Gene Clusters (CGCs) 
#  and substrate predictions.
# Produces: 
#   - {sample}_overview.txt
############################################################################
rule run_dbcan:
    input:
        proteome = os.path.join(FILTERED_FAA_DIR, "{sample}.faa"),
    output:
        summary = os.path.join(rp(config["dbcan_outdir"]), "{sample}", "{sample}_overview.txt"),
        done    = os.path.join(DBCAN_OUTDIR, "{sample}", "run_dbcan.done"),
    wildcard_constraints:
        sample = run_constraint("dbcan"),
    params:
        dbcan_outdir = os.path.join(rp(config["dbcan_outdir"]), "{sample}"),
        dbcan_sif    = rp(config["dbcan_sif"]),
        dbcan_bind   = rp(config["dbcan_bind"]),
        dbcan_db     = rp(config["dbcan_db"]),
    threads: config.get("threads", 4)

    log:
        os.path.join(DBCAN_OUTDIR, "{sample}", "logs", "run_dbcan.log"),
    shell:
        r"""
        set -euo pipefail
        exec > >(tee -a {log}) 2>&1
        mkdir -p "$(dirname {log})"
        echo "[$(date)] Attempting dbCAN for {wildcards.sample}"

        bash scripts/gene_annotation/dbcan/dbcan.sh \
            "{input.proteome}" \
            "{params.dbcan_outdir}" \
            "{params.dbcan_bind}" \
            "{params.dbcan_sif}" \
            "{params.dbcan_db}"

        echo "[$(date)] dbCAN completed for {wildcards.sample}"
        echo "done" > {output.done}
        exec 1>&- 2>&-
        wait

        """

############################################################################
# Rule: clean_dbcan 
# Script: 
#   - scripts/gene_annotation/dbcan/clean_dbcan.py
# Goal: processes dbCAN overview files and collapses predictions 
# from 3 tools to one summary prediction
# Produces:
#   - {sample}_dbcan_summary.txt
# Note: 
#   - Any error disagreements are deleted
############################################################################
rule clean_dbcan:
    input:
        annotations = lambda wc: DBCAN_OVERVIEW(wc.sample),
    output:
        summary = os.path.join(rp(config["dbcan_outdir"]), "{sample}", "{sample}_dbcan_summary.txt"),
        done        = os.path.join(DBCAN_OUTDIR, "{sample}", "clean_dbcan.done"),
    threads: 1
    log:
        os.path.join(DBCAN_OUTDIR, "{sample}", "logs", "clean_dbcan.log"),
    shell:
        r"""
        set -euo pipefail
        exec > >(tee -a {log}) 2>&1
        mkdir -p "$(dirname {log})"

        echo "[$(date)] Cleaning dbCAN for {wildcards.sample}"

        python3 scripts/gene_annotation/dbcan/clean_dbcan.py \
            "{input.annotations}" \
            > "{output.summary}"
        
        # remove error disagreements
        sed -i '/ERROR/d' "{output.summary}"
        
        echo "[$(date)] dbCAN cleaning completed for {wildcards.sample}"
        echo "done" > {output.done}
        exec 1>&- 2>&-
        wait
        """


############################################################################
# Rule: summarize_dbcan  
# Script: 
#   - scripts/gene_annotation/dbcan/combine_dbcan.py
# Goal: Combines per-species dbCAN CAZyme summary TXTs into one multi-species
# table, annotated with grouping_key.tsv.
# Produces: 
#   - dbcan_combined.tsv
# Note: 
#   - aggregate — runs once all dbCAN jobs finish
############################################################################
rule summarize_dbcan:
    input:
        grouping_key = GROUPING_KEY,
        txt_files    = lambda wc: expand(
            os.path.join(DBCAN_OUTDIR, "{sample}", "{sample}_dbcan_summary.txt"),
            sample=get_filtered_samples(wc),
        ),
        faa_files    = lambda wc: expand(
            os.path.join(FILTERED_FAA_DIR, "{sample}.faa"),
            sample=get_filtered_samples(wc),
        ),
    output:
        summary = os.path.join(DBCAN_OUTDIR, "dbcan_combined.tsv"),
        done    = os.path.join(DBCAN_OUTDIR, "summarize_dbcan.done"),
    threads: 1
    log:
        os.path.join(DBCAN_OUTDIR, "logs", "summarize_dbcan.log"),
    shell:
        r"""
        set -euo pipefail
        exec > >(tee -a {log}) 2>&1
        mkdir -p "$(dirname {log})"

        echo "[$(date)] Combining dbCAN CAZyme results"

        TXT_LIST=$(mktemp)
        FAA_LIST=$(mktemp)
        trap "rm -f $TXT_LIST $FAA_LIST" EXIT

        printf '%s\n' {input.txt_files} > "$TXT_LIST"
        printf '%s\n' {input.faa_files} > "$FAA_LIST"

        python3 scripts/gene_annotation/dbcan/combine_dbcan.py \
            --txt-list     "$TXT_LIST" \
            --faa-list     "$FAA_LIST" \
            --grouping-key "{input.grouping_key}" \
            --output       "{output.summary}"

        echo "[$(date)] summarize_cazyme done"
        echo "done" > {output.done}
        exec 1>&- 2>&-
        wait
        """


############################################################################
# Rule: dbcan_stats
# Script: 
#   - scripts/gene_annotation/dbcan/dbcan_stats.py
# Goal: to calculate summary statistics for each taxonomic group 
#   (config["dbcan_groups"]) on host_association or aerotolerance using
#   ttests and mann whitney 
# Produces: 
#   - {group}_dbcan_stats.tsv
#           - per taxonomic group — one job per group
############################################################################
DBCAN_STATS_OUTDIR = os.path.join(DBCAN_OUTDIR, "stats")

rule dbcan_stats:
    input:
        combined = os.path.join(DBCAN_OUTDIR, "dbcan_combined.tsv"),
    output:
        tsv  = os.path.join(DBCAN_STATS_OUTDIR, "{group}_dbcan_stats.tsv"),
        done = os.path.join(DBCAN_OUTDIR, "{group}_dbcan_stats.done"),
    params:
        group_col   = lambda wc: DBCAN_GROUP_COL_MAP.get(wc.group, "phylum"),
        compare_col = config.get("dbcan_compare_col", "host_association"),
        metric      = config.get("dbcan_metric",      "pct_genes"),
        alpha       = config.get("stats_alpha",        0.05),
    threads: 1
    log:
        os.path.join(DBCAN_OUTDIR, "logs", "{group}_dbcan_stats.log"),
    conda:
        "envs/scipy_numpy.yaml"
    shell:
        r"""
        set -euo pipefail
        exec > >(tee -a {log}) 2>&1
        mkdir -p "$(dirname {log})"

        echo "[$(date)] Running dbCAN stats for group '{wildcards.group}'"

        mkdir -p "{DBCAN_STATS_OUTDIR}"

        python3 scripts/gene_annotation/dbcan/dbcan_stats.py \
            --input       "{input.combined}" \
            --output      "{output.tsv}" \
            --group       "{wildcards.group}" \
            --group-col   "{params.group_col}" \
            --compare-col "{params.compare_col}" \
            --metric      "{params.metric}" \
            --alpha       {params.alpha}

        echo "[$(date)] dbcan_stats done for '{wildcards.group}'"
        echo "done" > {output.done}
        exec 1>&- 2>&-
        wait
        """

############################################################################
# Rule: merge_dbcan_stats  (aggregate — runs once all dbcan_stats finish)
# Script: 
#   - scripts/gene_annotation/dbcan/all_dbcan_stats.py
# Goal: 
#   - Merges per-lineage dbCAN stats TSVs into one wide-format table for
#   comparison across lineages. (Mirrors merge_interpro_stats)
# Produces: 
#   - all_lineages_dbcan_stats.tsv
# Note: 
#   = config["dbcan_cazyme_list"] : optional text file with CAZyme IDs to 
#     include; leave empty ("") to include all families
############################################################################
rule merge_dbcan_stats:
    input:
        stat_files = expand(
            os.path.join(DBCAN_OUTDIR, "stats", "{group}_dbcan_stats.tsv"),
            group=DBCAN_GROUPS,
        ),
        **({
            "cazyme_list": config["dbcan_cazyme_list"]
        } if config.get("dbcan_cazyme_list") else {}),
    output:
        summary = os.path.join(DBCAN_OUTDIR, "stats", "all_lineages_dbcan_stats.tsv"),
        done    = os.path.join(DBCAN_OUTDIR, "merge_dbcan_stats.done"),
    params:
        labels      = ",".join(DBCAN_GROUPS),
        cazyme_list = config.get("dbcan_cazyme_list", ""),
    threads: 1
    log:
        os.path.join(DBCAN_OUTDIR, "logs", "merge_dbcan_stats.log"),
    shell:
        r"""
        set -euo pipefail
        exec > >(tee -a {log}) 2>&1
        mkdir -p "$(dirname {log})"

        echo "[$(date)] Merging per-lineage dbCAN stats"

        TSV_LIST=$(mktemp)
        trap "rm -f $TSV_LIST" EXIT

        printf '%s\n' {input.stat_files} > "$TSV_LIST"

        CAZYME_ARG=""
        if [ -n "{params.cazyme_list}" ]; then
            CAZYME_ARG="--cazyme-list {params.cazyme_list}"
        fi

        python3 scripts/gene_annotation/dbcan/all_dbcan_stats.py \
            --tsv-list "$TSV_LIST" \
            --labels   "{params.labels}" \
            --output   "{output.summary}" \
            $CAZYME_ARG

        echo "[$(date)] merge_dbcan_stats done"
        echo "done" > {output.done}
        exec 1>&- 2>&-
        wait
        """

############################################################################
# Rule: run_orthofinder
# Script: 
#   -  scripts/comp_genomics/orthofinder/orthofinder.sh
# Goal: To run orthofinder for orthogroup formation on whole dataset
# Modes (set via config orthofinder_mode):
#   - fresh: wipes existing output and runs from scratch
#   - add:   adds new samples to a previous run via -b flag
#            (requires orthofinder_prev_results in config)
# Produces (alot; these are key products): 
#   - Orthogroups.GeneCount.tsv
#   - Orthogroups.tsv
############################################################################
# Skipped entirely when existing_outputs.orthofinder is set (see top of file).
if not ORTHO_EXISTING:
    rule run_orthofinder:
        input:
            proteomes = lambda wc: expand(
                os.path.join(FILTERED_FAA_DIR, "{sample}.faa"),
                sample=get_filtered_samples(wc),
            ),
        output:
            genecounts  = os.path.join(rp(config["orthofinder_outdir"]), "Results_here", "Orthogroups", "Orthogroups.GeneCount.tsv"),
            orthogroups = os.path.join(rp(config["orthofinder_outdir"]), "Results_here", "Orthogroups", "Orthogroups.tsv"),
            done        = os.path.join(ORTHO_OUTDIR, "run_orthofinder.done"),
        threads: config.get("threads", 24),
        params:
            orthofinder_outdir = ORTHO_OUTDIR,
            protein_dir        = PROTEIN_DIR,
            mode               = config.get("orthofinder_mode", "fresh"),
            prev_results       = rp(config.get("orthofinder_prev_results", "")),
        log:
            os.path.join(p("outdir"), "comparative_genomics", "logs", "run_orthofinder.log"),
        conda:
            "envs/orthofinder.yaml"
        shell:
            r"""
            set -euo pipefail

            MODE="{params.mode}"
            PREV="{params.prev_results}"

            # Fresh mode: wipe output BEFORE the tee redirect is open,
            # so rm -rf doesn't delete the log directory we're writing to.
            if [ "$MODE" = "fresh" ]; then
                REAL_OUTDIR=$(realpath -m "{params.orthofinder_outdir}" 2>/dev/null \
                              || echo "{params.orthofinder_outdir}")
                # A previous run's Results_here (the baseline "add" mode builds
                # from) lives inside this same directory. Back it up before
                # wiping so a fresh run -- deliberate or from a stale config on
                # a retry -- can never destroy the only copy of prior results.
                if [ -d "$REAL_OUTDIR/Results_here" ]; then
                    BACKUP_DIR="${{REAL_OUTDIR}}_backup_$(date +%Y%m%d_%H%M%S)"
                    mkdir -p "$BACKUP_DIR"
                    mv "$REAL_OUTDIR/Results_here" "$BACKUP_DIR/Results_here"
                fi
                rm -rf "$REAL_OUTDIR"
            fi

            # (Re)create the log directory, then open the tee redirect.
            mkdir -p "$(dirname {log})"
            exec > >(tee -a {log}) 2>&1

            if [ "$MODE" = "fresh" ]; then
                echo "[$(date)] Fresh run — previous output removed"
                bash scripts/comp_genomics/orthofinder/orthofinder.sh \
                    "{params.protein_dir}" \
                    "{params.orthofinder_outdir}" \
                    "{threads}" \
                    ""

            elif [ "$MODE" = "add" ]; then
                if [ -z "$PREV" ]; then
                    echo "ERROR: orthofinder_mode=add requires orthofinder_prev_results to be set in config"
                    exit 1
                fi
                echo "[$(date)] Adding new samples using previous results at $PREV"
                bash scripts/comp_genomics/orthofinder/orthofinder.sh \
                    "{params.protein_dir}" \
                    "{params.orthofinder_outdir}" \
                    "{threads}" \
                    "$PREV"

            else
                echo "ERROR: Unknown orthofinder_mode '$MODE'. Must be 'fresh' or 'add'."
                exit 1
            fi

            echo "[$(date)] OrthoFinder completed."
            echo "done" > {output.done}
            exec 1>&- 2>&-
            wait
            """


############################################################################
# Rule: orthogroup_stats  (per lineage, like interpro_sum_stats)
# Script:
#   - scripts/comp_genomics/orthofinder/orthogroup_stats.py
# Goal: within one lineage (ortho_groups, default interpro_groups), test
#   orthogroup gene counts between the two labels of ortho_compare_col
#   (default host_association: HA vs FL). Mann-Whitney U, BH FDR.
#   log2fc = log2((HA_mean+1)/(FL_mean+1)) for host_association.
# Produces:
#   - orthogroup_stats/{group}/{group}_orthogroups.tsv
############################################################################
rule orthogroup_stats:
    input:
        genecount    = ORTHO_GENECOUNT,
        grouping_key = GROUPING_KEY,
        done         = ORTHO_DONE,
    output:
        tsv = os.path.join(ORTHO_STATS_OUTDIR, "{group}", "{group}_orthogroups.tsv"),
    wildcard_constraints:
        group = _sample_regex(ORTHO_GROUPS),
    params:
        subset_col  = lambda wc: ORTHO_GROUP_COL_MAP[wc.group],
        compare_col = ORTHO_COMPARE_COL,
        min_samples = config.get("ortho_min_samples", 2),
        min_nonzero = config.get("ortho_min_nonzero", 2),
        alpha       = config.get("stats_alpha", 0.05),
    threads: 1
    log:
        os.path.join(ORTHO_STATS_OUTDIR, "logs", "{group}_orthogroup_stats.log"),
    conda:
        "envs/scipy.yaml"
    shell:
        r"""
        python3 scripts/comp_genomics/orthofinder/orthogroup_stats.py \
            --orthogroups   "{input.genecount}" \
            --grouping-key  "{input.grouping_key}" \
            --subset-col    "{params.subset_col}" \
            --subset-value  "{wildcards.group}" \
            --grouping-cols "{params.compare_col}" \
            --min-samples   {params.min_samples} \
            --min-nonzero   {params.min_nonzero} \
            --alpha         {params.alpha} \
            --output        "{output.tsv}" 2> {log}
        """


############################################################################
# Rule: merge_orthogroup_stats
# Script:
#   - scripts/comp_genomics/orthofinder/merge_orthogroup_stats.py
# Goal: one wide table of every lineage's results, with n_lineages_sig and
#   n_lineages_target (significant AND log2fc passing ortho_log2fc_filter).
# Produces:
#   - orthogroup_stats/all_lineages_orthogroups.tsv
############################################################################
rule merge_orthogroup_stats:
    input:
        expand(os.path.join(ORTHO_STATS_OUTDIR, "{group}", "{group}_orthogroups.tsv"),
               group=ORTHO_GROUPS),
    output:
        tsv = os.path.join(ORTHO_STATS_OUTDIR, "all_lineages_orthogroups.tsv"),
    params:
        labels = " ".join(ORTHO_GROUPS),
        log2fc = ORTHO_LOG2FC_FILTER,
    threads: 1
    log:
        os.path.join(ORTHO_STATS_OUTDIR, "logs", "merge_orthogroup_stats.log"),
    shell:
        r"""
        python3 scripts/comp_genomics/orthofinder/merge_orthogroup_stats.py \
            --inputs {input} \
            --labels {params.labels} \
            --log2fc-filter "{params.log2fc}" \
            --output "{output.tsv}" 2> {log}
        """


############################################################################
# Rule: select_target_orthogroups
# Script:
#   - scripts/comp_genomics/orthofinder/select_target_orthogroups.py
# Goal: orthogroups to annotate per lineage: significant_bh == yes AND
#   log2fc passing ortho_log2fc_filter (">0" = HA-enriched, "<0" =
#   FL-enriched, "any" = both). If ortho_target_orthogroups is set, that
#   hand-picked list is used for every lineage instead.
# Produces:
#   - {group}/{group}_target_orthogroups.txt  (IDs)
#   - {group}/{group}_target_orthogroups.tsv  (their stats rows)
############################################################################
rule select_target_orthogroups:
    input:
        stats  = os.path.join(ORTHO_STATS_OUTDIR, "{group}", "{group}_orthogroups.tsv"),
        manual = [ORTHO_TARGET_FILE] if ORTHO_TARGET_FILE else [],
    output:
        ids = os.path.join(ORTHO_STATS_OUTDIR, "{group}", "{group}_target_orthogroups.txt"),
        tsv = os.path.join(ORTHO_STATS_OUTDIR, "{group}", "{group}_target_orthogroups.tsv"),
    wildcard_constraints:
        group = _sample_regex(ORTHO_GROUPS),
    params:
        manual = ORTHO_TARGET_FILE,
        log2fc = ORTHO_LOG2FC_FILTER,
    threads: 1
    log:
        os.path.join(ORTHO_STATS_OUTDIR, "logs", "{group}_select_target_orthogroups.log"),
    shell:
        r"""
        set -euo pipefail
        if [ -n "{params.manual}" ]; then
            # hand-picked list: keep those IDs and their stats rows
            grep -v '^#' "{params.manual}" | awk 'NF' > "{output.ids}"
            awk -F'\t' 'NR==FNR {{keep[$1]=1; next}} FNR==1 || ($1 in keep)' \
                "{output.ids}" "{input.stats}" > "{output.tsv}"
            echo "{wildcards.group}: using {params.manual}" > {log}
        else
            python3 scripts/comp_genomics/orthofinder/select_target_orthogroups.py \
                --input         "{input.stats}" \
                --log2fc-filter "{params.log2fc}" \
                --output-ids    "{output.ids}" \
                --output-tsv    "{output.tsv}" 2> {log}
        fi
        """


############################################################################
# Rule: pull_orthogroup_annots
# Script:
#   - scripts/comp_genomics/orthofinder/pull_all_annots.py
# Goal: the full InterProScan row for every gene in the lineage's target
#   orthogroups (filtered samples' {sample}_interprosum.tsv). Genes from
#   other lineages in the same orthogroup are included too.
# Produces:
#   - {group}/{group}_annots_in_orthogroups.tsv
############################################################################
rule pull_orthogroup_annots:
    input:
        targets     = os.path.join(ORTHO_STATS_OUTDIR, "{group}", "{group}_target_orthogroups.txt"),
        orthogroups = ORTHO_OG_TSV,
        done        = ORTHO_DONE,
        interprosum = interpro_tables,   # cleaned where contig QC made them
    output:
        tsv = os.path.join(ORTHO_STATS_OUTDIR, "{group}", "{group}_annots_in_orthogroups.tsv"),
    wildcard_constraints:
        group = _sample_regex(ORTHO_GROUPS),
    threads: 1
    log:
        os.path.join(ORTHO_STATS_OUTDIR, "logs", "{group}_pull_orthogroup_annots.log"),
    shell:
        r"""
        set -euo pipefail
        IPR_LIST=$(mktemp)
        trap "rm -f $IPR_LIST" EXIT
        printf '%s\n' {input.interprosum} > "$IPR_LIST"

        python3 scripts/comp_genomics/orthofinder/pull_all_annots.py \
            --orthogroups-file  "{input.targets}" \
            --orthogroups       "{input.orthogroups}" \
            --interpro-tsv-list "$IPR_LIST" \
            --output            "{output.tsv}" 2> {log}
        """


############################################################################
# Rules: annotate_orthogroup_stats (per lineage) / combine_target_orthogroups
# Script:
#   - scripts/comp_genomics/orthofinder/annotate_ortho_stats.py
# Goal: add domain_ids / domain_names to the target orthogroups' stats rows,
#   then stack all lineages into one table (first column "group").
# Produces:
#   - {group}/{group}_target_orthogroups_with_domains.tsv
#   - target_orthogroups_with_domains.tsv
############################################################################
rule annotate_orthogroup_stats:
    input:
        stats  = os.path.join(ORTHO_STATS_OUTDIR, "{group}", "{group}_target_orthogroups.tsv"),
        annots = os.path.join(ORTHO_STATS_OUTDIR, "{group}", "{group}_annots_in_orthogroups.tsv"),
    output:
        tsv = os.path.join(ORTHO_STATS_OUTDIR, "{group}", "{group}_target_orthogroups_with_domains.tsv"),
    wildcard_constraints:
        group = _sample_regex(ORTHO_GROUPS),
    threads: 1
    log:
        os.path.join(ORTHO_STATS_OUTDIR, "logs", "{group}_annotate_orthogroup_stats.log"),
    shell:
        r"""
        python3 scripts/comp_genomics/orthofinder/annotate_ortho_stats.py \
            --orthogroup-stats "{input.stats}" \
            --domain-hits      "{input.annots}" \
            --output           "{output.tsv}" 2> {log}
        """

rule combine_target_orthogroups:
    input:
        expand(os.path.join(ORTHO_STATS_OUTDIR, "{group}", "{group}_target_orthogroups_with_domains.tsv"),
               group=ORTHO_GROUPS),
    output:
        tsv = os.path.join(ORTHO_STATS_OUTDIR, "target_orthogroups_with_domains.tsv"),
    params:
        labels = " ".join(ORTHO_GROUPS),
    threads: 1
    shell:
        r"""
        set -euo pipefail
        files=({input}); labels=({params.labels})
        : > "{output.tsv}"
        for i in "${{!files[@]}}"; do
            awk -F'\t' -v OFS='\t' -v g="${{labels[$i]}}" -v first=$i \
                'FNR==1 {{ if (first==0) print "group", $0; next }} {{ print g, $0 }}' \
                "${{files[$i]}}" >> "{output.tsv}"
        done
        """


############################################################################
# Rule: run_diamond
# Script: 
#   - scripts/comp_genomics/alien/diamond.sh
# Goal: Run diamond (self vs self and self vs db) on all proteomes
# Produces: 
#   - {sample}_BS.out (Self output)
#   - {sample}_BN.out (DB output)
############################################################################
rule run_diamond:
    input:
        proteome = os.path.join(FILTERED_FAA_DIR, "{sample}.faa"),
    output:
        bs   = os.path.join(DIAMOND_OUTDIR, "{sample}", "{sample}_BS.out"),
        bn   = os.path.join(DIAMOND_OUTDIR, "{sample}", "{sample}_BN.out"),
        done = os.path.join(DIAMOND_OUTDIR, "{sample}", "run_diamond.done"),
    wildcard_constraints:
        sample = run_constraint("diamond"),
    params:
        diamond_outdir = DIAMOND_OUTDIR,
        diamond_db     = rp(config["diamond_db"]),
        tmp_dir        = rp(config["tmp_dir"]),
    threads: config.get("threads", 4)

    log:
        os.path.join(ALIEN_OUTDIR, "{sample}", "logs", "run_diamond.log"),
    conda:
        "envs/diamond.yaml"
    shell:
        r"""
        set -euo pipefail
        exec > >(tee -a {log}) 2>&1
        mkdir -p "$(dirname {log})"
        echo "[$(date)] Running Diamond for {wildcards.sample}"

        bash scripts/comp_genomics/alien/diamond.sh \
            "{input.proteome}" \
            "{params.diamond_outdir}" \
            "{params.diamond_db}" \
            "{params.tmp_dir}"

        echo "[$(date)] Diamond completed for {wildcards.sample}"
        echo "done" > {output.done}
        exec 1>&- 2>&-
        wait

        """


############################################################################
# Rule: run_alien
# Script: 
#   - scripts/comp_genomics/alien/alien_skip.sh
# Goal: Identify alien index scores for each sample
# Produces: 
#   - {sample}_alien.tsv
############################################################################
rule run_alien:
    input:
        bs = lambda wc: DIAMOND_BS(wc.sample),
        bn = lambda wc: DIAMOND_BN(wc.sample),
    output:
        summary = os.path.join(ALIEN_OUTDIR, "{sample}", "{sample}_alien.tsv"),
        done    = os.path.join(ALIEN_OUTDIR, "{sample}", "run_alien.done"),
    wildcard_constraints:
        sample = run_constraint("alien"),
    params:
        alien_outdir    = ALIEN_OUTDIR,
        alien_script    = rp(config["alien_script"]),
        recipient     = config["recipient"],
        skip_lineages = config["skip_lineages"],
        sqlite_taxa   = rp(config["sqlite_taxa"]),

    threads: config.get("threads", 4)

    log:
        os.path.join(ALIEN_OUTDIR, "{sample}", "logs", "run_alien.log"),
    conda:
        "envs/alien.yaml"
    shell:
        r"""
        set -euo pipefail
        exec > >(tee -a {log}) 2>&1
        mkdir -p "$(dirname {log})"
        echo "[$(date)] Running Alien for {wildcards.sample}"

        bash scripts/comp_genomics/alien/alien_skip.sh \
            "{params.alien_outdir}" \
            "{params.alien_script}" \
            "{input.bs}" \
            "{input.bn}" \
            "{params.recipient}" \
            "{params.skip_lineages}" \
            "{params.sqlite_taxa}"

        echo "[$(date)] Alien completed for {wildcards.sample}"
        echo "done" > {output.done}
        exec 1>&- 2>&-
        wait

        """

############################################################################
# Rule: alien_add_annotations
# Script: 
#   - scripts/comp_genomics/alien/add_ipr_caz.py
# Goal: add dbcan and interproscan annotations to alien output 
# Produces: 
#   - {sample}_alien_ipr.tsv
############################################################################
rule alien_add_annotations:
    input:
        alien = lambda wc: alien_table(wc.sample),      # cleaned if contig QC made one
        ipr   = lambda wc: interpro_table(wc.sample),   # cleaned if contig QC made one
        dbcan = os.path.join(DBCAN_OUTDIR,    "{sample}", "{sample}_dbcan_summary.txt"),
    output:
        tsv  = os.path.join(ALIEN_OUTDIR, "{sample}", "{sample}_alien_ipr.tsv"),
        done = os.path.join(ALIEN_OUTDIR, "{sample}", "alien_add_annotations.done"),
    params:
        outdir = os.path.join(ALIEN_OUTDIR, "{sample}"),
    threads: 1
    log:
        os.path.join(ALIEN_OUTDIR, "{sample}", "logs", "alien_add_annotations.log"),
    shell:
        r"""
        set -euo pipefail
        exec > >(tee -a {log}) 2>&1
        mkdir -p "$(dirname {log})"

        echo "[$(date)] Annotating alien output for {wildcards.sample}"

        python3 scripts/comp_genomics/alien/add_ipr_caz.py \
            --alien  "{input.alien}" \
            --ipr    "{input.ipr}" \
            --dbcan  "{input.dbcan}" \
            --outdir "{params.outdir}"

        echo "[$(date)] Done annotating alien output for for {wildcards.sample}"
        echo "done" > {output.done}
        exec 1>&- 2>&-
        wait
        """


############################################################################
# Alien summary stats + neighboring-gene analysis
# Samples used if passed BUSCO filtering AND have coordinates
############################################################################
def alien_coord_samples(wildcards):
    return [s for s in get_filtered_samples(wildcards) if has_coords(s)]

if COORDS_ENABLED:

    ########################################################################
    # Rule: build_combined_coords
    # Script:
    #   - scripts/comp_genomics/alien/build_combined_coords.py
    #     (uses suggest_gtf_coords_options.py, extract_gtf_coords.py,
    #      extract_gff3_coords.py, extract_metaeuk_gff_coords.py)
    # Goal: replaces run_coord_groupings.sh + the extract_*_coords.py calls +
    #   the awk merge. For each sample, picks the feature type / ID attribute /
    #   transform whose IDs best match that sample's interprosum Gene column,
    #   extracts coordinates with it, and merges everything into one file.
    #   MetaEuk-predicted samples use extract_metaeuk_gff_coords directly.
    # Produces:
    #   - coords/combined_coords.tsv
    #   - coords/coord_choice_summary.tsv   (settings chosen per sample)
    #   - coords/needs_manual_review.txt    (samples left out, with reason)
    ########################################################################
    rule build_combined_coords:
        input:
            coords      = lambda wc: [COORDS(s) for s in alien_coord_samples(wc)],
            interprosum = lambda wc: [os.path.join(INTERPRO_OUTDIR, s, f"{s}_interprosum.tsv")
                                      for s in alien_coord_samples(wc)],
            gp_done     = lambda wc: [os.path.join(GP_OUTDIR, s, "gene_prediction.done")
                                      for s in alien_coord_samples(wc) if s in FNA_SAMPLES],
        output:
            tsv     = COMBINED_COORDS,
            summary = os.path.join(ALIEN_STATS_OUTDIR, "coords", "coord_choice_summary.tsv"),
            review  = os.path.join(ALIEN_STATS_OUTDIR, "coords", "needs_manual_review.txt"),
        params:
            outdir     = os.path.join(ALIEN_STATS_OUTDIR, "coords"),
            samples    = lambda wc: " ".join(alien_coord_samples(wc)),
            predicted  = lambda wc: " ".join(s for s in alien_coord_samples(wc) if s in FNA_SAMPLES),
            # lambdas so Snakemake doesn't try to fill in {sample} itself
            coords_tmpl = lambda wc: os.path.join(COORD_DIR, "{sample}.coords"),
            ipr_tmpl    = lambda wc: os.path.join(INTERPRO_OUTDIR, "{sample}", "{sample}_interprosum.tsv"),
            done_tmpl   = lambda wc: os.path.join(GP_OUTDIR, "{sample}", "gene_prediction.done"),
            min_frac    = config.get("alien_coord_min_match_frac", 0.8),
        threads: 1
        log:
            os.path.join(ALIEN_STATS_OUTDIR, "logs", "build_combined_coords.log"),
        shell:
            r"""
            set -euo pipefail
            exec > >(tee -a {log}) 2>&1

            echo "[$(date)] Building combined coordinates"
            python3 scripts/comp_genomics/alien/build_combined_coords.py \
                --samples {params.samples} \
                --predicted-samples {params.predicted} \
                --coords-template      "{params.coords_tmpl}" \
                --interprosum-template "{params.ipr_tmpl}" \
                --gp-done-template     "{params.done_tmpl}" \
                --outdir               "{params.outdir}" \
                --min-match-frac       {params.min_frac}

            echo "[$(date)] build_combined_coords done"
            exec 1>&- 2>&-
            wait
            """

    ########################################################################
    # Rule: alien_sum_stats  (one job per group in alien_stats_groups)
    # Script:
    #   - scripts/comp_genomics/alien/alien_sum_stats.py
    # Goal: for each domain in alien_domains_file, within one taxonomic group:
    #   - are alien scores of genes carrying it different between HA and FL?
    #   - for genes with alien_score > alien_threshold, is each one elevated
    #     vs its immediate genomic neighbors? (median/MAD Crawford-Howell, FDR)
    # Produces:
    #   - {group}/{group}_domain_level.tsv
    #   - {group}/{group}_gene_level.tsv
    #   - {group}/{group}_domain_coverage.tsv  (why a domain is/isn't present)
    ########################################################################
    rule alien_sum_stats:
        input:
            coords       = COMBINED_COORDS,
            domains      = rp(config.get("alien_domains_file") or config["ipr_entry_list"]),
            grouping_key = GROUPING_KEY,
            interprosum  = interpro_tables,   # cleaned where contig QC made them
            alien        = lambda wc: [os.path.join(ALIEN_OUTDIR, s, f"{s}_alien_ipr.tsv")
                                       for s in interpro_samples(wc)],
        output:
            domain_level = os.path.join(ALIEN_STATS_OUTDIR, "{group}", "{group}_domain_level.tsv"),
            gene_level   = os.path.join(ALIEN_STATS_OUTDIR, "{group}", "{group}_gene_level.tsv"),
            coverage     = os.path.join(ALIEN_STATS_OUTDIR, "{group}", "{group}_domain_coverage.tsv"),
        wildcard_constraints:
            group = _sample_regex(ALIEN_STATS_GROUPS),
        params:
            prefix    = os.path.join(ALIEN_STATS_OUTDIR, "{group}", "{group}"),
            threshold = config.get("alien_threshold", 0.2),
            alpha     = config.get("stats_alpha", 0.05),
        threads: 1
        log:
            os.path.join(ALIEN_STATS_OUTDIR, "logs", "{group}_alien_sum_stats.log"),
        conda:
            "envs/scipy.yaml"
        shell:
            r"""
            set -euo pipefail
            exec > >(tee -a {log}) 2>&1

            IPR_LIST=$(mktemp)
            ALIEN_LIST=$(mktemp)
            trap "rm -f $IPR_LIST $ALIEN_LIST" EXIT
            printf '%s\n' {input.interprosum} > "$IPR_LIST"
            printf '%s\n' {input.alien}       > "$ALIEN_LIST"

            echo "[$(date)] alien_sum_stats for {wildcards.group}"
            python3 scripts/comp_genomics/alien/alien_sum_stats.py \
                --domains-file      "{input.domains}" \
                --interpro-tsv-list "$IPR_LIST" \
                --coords            "{input.coords}" \
                --alien-files       "$ALIEN_LIST" \
                --grouping-key      "{input.grouping_key}" \
                --group             "{wildcards.group}" \
                --alien-threshold   {params.threshold} \
                --alpha             {params.alpha} \
                --output-prefix     "{params.prefix}"

            echo "[$(date)] alien_sum_stats done for {wildcards.group}"
            exec 1>&- 2>&-
            wait
            """

    ########################################################################
    # Rules: filter_sig_alien_domains (per group) / combine_sig_alien_domains
    # Script:
    #   - scripts/comp_genomics/alien/filter_sig_alien_domains.py
    # Goal: from *_domain_level.tsv keep domains with
    #   pct_HA_sig_vs_neighbors > 0 (not NA) and pct_FL_sig_vs_neighbors
    #   0 or NA, sorted by mean_HA (descending).
    # Produces:
    #   - {group}/{group}_sig_alien_domains.tsv
    #   - sig_alien_domains.tsv   (all groups together; see "group" column)
    ########################################################################
    rule filter_sig_alien_domains:
        input:
            domain_level = os.path.join(ALIEN_STATS_OUTDIR, "{group}", "{group}_domain_level.tsv"),
        output:
            tsv = os.path.join(ALIEN_STATS_OUTDIR, "{group}", "{group}_sig_alien_domains.tsv"),
        wildcard_constraints:
            group = _sample_regex(ALIEN_STATS_GROUPS),
        threads: 1
        log:
            os.path.join(ALIEN_STATS_OUTDIR, "logs", "{group}_filter_sig_alien_domains.log"),
        shell:
            r"""
            python3 scripts/comp_genomics/alien/filter_sig_alien_domains.py \
                --input  "{input.domain_level}" \
                --output "{output.tsv}" 2> {log}
            """

    rule combine_sig_alien_domains:
        input:
            domain_level = expand(
                os.path.join(ALIEN_STATS_OUTDIR, "{group}", "{group}_domain_level.tsv"),
                group=ALIEN_STATS_GROUPS,
            ),
        output:
            tsv = os.path.join(ALIEN_STATS_OUTDIR, "sig_alien_domains.tsv"),
        threads: 1
        log:
            os.path.join(ALIEN_STATS_OUTDIR, "logs", "combine_sig_alien_domains.log"),
        shell:
            r"""
            python3 scripts/comp_genomics/alien/filter_sig_alien_domains.py \
                --input  {input.domain_level} \
                --output "{output.tsv}" 2> {log}
            """


############################################################################
# Contig contamination QC + removal (from get_cils/)
# Only for samples in contig_qc_groups (default: Ciliates). Runs after
# alien and InterProScan, and needs combined_coords.tsv.
#
#   select_contig_qc_samples   -> group_samples.txt, group_alien_paths.txt
#   contig_contamination_qc    -> contig_qc_summary.tsv, sample_coverage.tsv
#                                 (contig_alien_qc.py: mean alien score per
#                                  contig; flagged if >= contig_qc_flag_threshold)
#   contig_contamination_pct   -> pct_contamination.tsv
#                                 (sample_contamination_pct.py: % contigs/genes flagged)
#   contigs_to_remove          -> contigs_to_remove.tsv, excluded_samples.txt
#                                 (samples with >= contig_qc_pct_threshold % of contigs
#                                  flagged are excluded; the rest lose flagged contigs)
#   remove_contaminated_contigs -> clean_interpro/{sample}_interprosum.clean.tsv
#                                 (filter_clean_interpro.py), clean_interpro_coverage.tsv
############################################################################
if CONTIG_QC_ENABLED:
    rule select_contig_qc_samples:
        input:
            grouping_key = GROUPING_KEY,
            # ALIEN_TSV: reused existing_outputs.alien file if there is one
            alien = lambda wc: [ALIEN_TSV(s) for s in get_filtered_samples(wc)],
        output:
            paths   = os.path.join(CONTIG_QC_OUTDIR, "group_alien_paths.txt"),
            samples = os.path.join(CONTIG_QC_OUTDIR, "group_samples.txt"),
        params:
            groups = CONTIG_QC_GROUP_ARGS,
        threads: 1
        log:
            os.path.join(CONTIG_QC_OUTDIR, "logs", "select_contig_qc_samples.log"),
        shell:
            r"""
            python3 scripts/comp_genomics/alien/select_group_samples.py \
                --grouping-key   "{input.grouping_key}" \
                --groups         {params.groups} \
                --suffix         _alien.tsv \
                --paths          {input.alien} \
                --output-paths   "{output.paths}" \
                --output-samples "{output.samples}" 2> {log}
            """

    rule contig_contamination_qc:
        input:
            paths  = os.path.join(CONTIG_QC_OUTDIR, "group_alien_paths.txt"),
            coords = COMBINED_COORDS,
        output:
            summary  = os.path.join(CONTIG_QC_OUTDIR, "contig_qc_summary.tsv"),
            coverage = os.path.join(CONTIG_QC_OUTDIR, "sample_coverage.tsv"),
        params:
            min_genes      = config.get("contig_qc_min_genes", 3),
            gene_threshold = config.get("alien_threshold", 0.2),
            flag_threshold = config.get("contig_qc_flag_threshold", 0.5),
        threads: 1
        log:
            os.path.join(CONTIG_QC_OUTDIR, "logs", "contig_contamination_qc.log"),
        shell:
            r"""
            python3 scripts/comp_genomics/alien/contig_alien_qc.py \
                --alien-files     "{input.paths}" \
                --gene-contig-map "{input.coords}" \
                --map-first \
                --min-genes       {params.min_genes} \
                --gene-threshold  {params.gene_threshold} \
                --flag-threshold  {params.flag_threshold} \
                --output          "{output.summary}" \
                --sample-coverage-output "{output.coverage}" 2> {log}
            """

    rule contig_contamination_pct:
        input:
            summary = os.path.join(CONTIG_QC_OUTDIR, "contig_qc_summary.tsv"),
        output:
            tsv = os.path.join(CONTIG_QC_OUTDIR, "pct_contamination.tsv"),
        threads: 1
        log:
            os.path.join(CONTIG_QC_OUTDIR, "logs", "contig_contamination_pct.log"),
        shell:
            r"""
            python3 scripts/comp_genomics/alien/sample_contamination_pct.py \
                --summary "{input.summary}" \
                --output  "{output.tsv}" 2> {log}
            """

    rule contigs_to_remove:
        input:
            contig_summary = os.path.join(CONTIG_QC_OUTDIR, "contig_qc_summary.tsv"),
            sample_summary = os.path.join(CONTIG_QC_OUTDIR, "pct_contamination.tsv"),
        output:
            contigs  = os.path.join(CONTIG_QC_OUTDIR, "contigs_to_remove.tsv"),
            excluded = os.path.join(CONTIG_QC_OUTDIR, "excluded_samples.txt"),
        params:
            pct_threshold = config.get("contig_qc_pct_threshold", 10),
        threads: 1
        log:
            os.path.join(CONTIG_QC_OUTDIR, "logs", "contigs_to_remove.log"),
        shell:
            r"""
            python3 scripts/comp_genomics/alien/contigs_to_remove.py \
                --contig-summary "{input.contig_summary}" \
                --sample-summary "{input.sample_summary}" \
                --pct-threshold  {params.pct_threshold} \
                --contigs-to-remove-output "{output.contigs}" \
                --excluded-samples-output  "{output.excluded}" 2> {log}
            """

    # checkpoint: downstream rules look for the cleaned tables after it runs
    checkpoint remove_contaminated_contigs:
        input:
            samples  = os.path.join(CONTIG_QC_OUTDIR, "group_samples.txt"),
            coords   = COMBINED_COORDS,
            contigs  = os.path.join(CONTIG_QC_OUTDIR, "contigs_to_remove.tsv"),
            excluded = os.path.join(CONTIG_QC_OUTDIR, "excluded_samples.txt"),
            interprosum = lambda wc: [os.path.join(INTERPRO_OUTDIR, s, f"{s}_interprosum.tsv")
                                      for s in get_filtered_samples(wc)],
            # original alien tables (ALIEN_TSV), the same ones contig QC scored
            alien       = lambda wc: [ALIEN_TSV(s) for s in get_filtered_samples(wc)],
        output:
            coverage = os.path.join(CLEAN_INTERPRO_DIR, "clean_interpro_coverage.tsv"),
            # read by interpro_table() / interpro_samples() downstream
            excluded = os.path.join(CLEAN_INTERPRO_DIR, "excluded_samples.txt"),
            cleaned  = os.path.join(CLEAN_INTERPRO_DIR, "cleaned_samples.txt"),
            # read by alien_table() downstream
            alien_coverage = os.path.join(CLEAN_ALIEN_DIR, "clean_alien_coverage.tsv"),
            alien_cleaned  = os.path.join(CLEAN_ALIEN_DIR, "cleaned_samples.txt"),
        params:
            outdir       = CLEAN_INTERPRO_DIR,
            alien_outdir = CLEAN_ALIEN_DIR,
        threads: 1
        log:
            os.path.join(CONTIG_QC_OUTDIR, "logs", "remove_contaminated_contigs.log"),
        shell:
            r"""
            set -euo pipefail
            # clear cleaned tables from earlier runs so cleaned_samples.txt
            # only lists this run's
            rm -f "{params.outdir}"/*_interprosum.clean.tsv
            # only the group's samples: keep interprosum paths whose sample is listed
            IPR_LIST=$(mktemp)
            trap "rm -f $IPR_LIST" EXIT
            printf '%s\n' {input.interprosum} \
                | awk 'NR==FNR {{keep[$1]=1; next}}
                       {{n=split($0, a, "/"); s=a[n]; sub(/_interprosum\.tsv$/, "", s); if (s in keep) print}}' \
                      "{input.samples}" - > "$IPR_LIST"

            python3 scripts/comp_genomics/alien/filter_clean_interpro.py \
                --interpro-tsv-list "$IPR_LIST" \
                --coords            "{input.coords}" \
                --contigs-to-remove "{input.contigs}" \
                --excluded-samples  "{input.excluded}" \
                --output-dir        "{params.outdir}" \
                --coverage-output   "{output.coverage}" 2> {log}

            # samples that now have a cleaned table, and the excluded list
            find "{params.outdir}" -maxdepth 1 -name '*_interprosum.clean.tsv' \
                | sed 's|.*/||; s|_interprosum\.clean\.tsv$||' | sort > "{output.cleaned}"
            cp "{input.excluded}" "{output.excluded}"

            # same for the alien tables
            mkdir -p "{params.alien_outdir}"
            rm -f "{params.alien_outdir}"/*_alien.clean.tsv
            ALIEN_LIST=$(mktemp)
            trap "rm -f $IPR_LIST $ALIEN_LIST" EXIT
            printf '%s\n' {input.alien} \
                | awk 'NR==FNR {{keep[$1]=1; next}}
                       {{n=split($0, a, "/"); s=a[n]; sub(/_alien\.tsv$/, "", s); if (s in keep) print}}' \
                      "{input.samples}" - > "$ALIEN_LIST"

            python3 scripts/comp_genomics/alien/filter_clean_alien.py \
                --alien-tsv-list    "$ALIEN_LIST" \
                --coords            "{input.coords}" \
                --contigs-to-remove "{input.contigs}" \
                --excluded-samples  "{input.excluded}" \
                --output-dir        "{params.alien_outdir}" \
                --coverage-output   "{output.alien_coverage}" 2>> {log}

            find "{params.alien_outdir}" -maxdepth 1 -name '*_alien.clean.tsv' \
                | sed 's|.*/||; s|_alien\.clean\.tsv$||' | sort > "{output.alien_cleaned}"
            """


############################################################################
# PLOTS
# Each rule writes its figures (+ any table behind them) to the tool's own
# plots/ folder and copies the main PDF into PLOT_OUTDIR (plot_outdir).
# All R scripts run in envs/r_plots.yaml.
#
#   plot_busco               busco/plots/busco_completeness.{pdf,png}
#   plot_kofam_modules       kofam/plots/lifestyle_module_heatmap.{pdf,png}
#   plot_interpro            interproscan/plots/fig_*_summary.{pdf,png} + tables
#   plot_dbcan               dbcan/plots/dbcan_ha_enriched.{pdf,png,tsv}
#   plot_orthogroup_volcano  orthofinder/plots/orthogroup_volcano.{pdf,png}
#   plot_alien_hist          alien_out/plots/alien_histograms/
#   hgt_tables_summary,      alien_out/plots/hgt/  (only if HGT_ENABLED)
#   plot_hgt
############################################################################

############################################################################
# Rule: plot_busco
# Script:
#   - scripts/data_cleaning/plot_busco_completeness.R
# Goal: % complete per sample, coloured by taxonomic group. Dashed line =
#   busco_min_complete (the floor; filter_busco.py also applies an IQR
#   fence, so check the x marks, which come from removed_samples.txt).
############################################################################
rule plot_busco:
    input:
        tsv          = os.path.join(BUSCO_OUTDIR, "busco_summary.tsv"),
        removed      = os.path.join(BUSCO_OUTDIR, "removed_samples.txt"),
        grouping_key = GROUPING_KEY,
    output:
        pdf  = os.path.join(BUSCO_PLOT_DIR, "busco_completeness.pdf"),
        png  = os.path.join(BUSCO_PLOT_DIR, "busco_completeness.png"),
        main_copy = os.path.join(PLOT_OUTDIR, "busco_completeness.pdf"),
    params:
        cutoff = config.get("busco_min_complete", 10),
    threads: 1
    log:
        os.path.join(BUSCO_PLOT_DIR, "logs", "plot_busco.log"),
    conda:
        "envs/r_plots.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname {log})" "$(dirname {output.main_copy})"
        for f in {output.pdf} {output.png}; do
            Rscript scripts/data_cleaning/plot_busco_completeness.R \
                "{input.tsv}" "{input.grouping_key}" "$f" {params.cutoff} "{input.removed}" 2>> {log}
        done
        cp "{output.pdf}" "{output.main_copy}"
        """

############################################################################
# Rule: plot_kofam_modules
# Script:
#   - scripts/gene_annotation/kofam/KEGG_modules/lifestyle_module_heatmap.R
# Goal: % functional per module (FL aerobic | FL anaerobic | HA anaerobic)
#   for the modules listed in the script's MODULE_BLOCKS (sterols,
#   branched-chain amino acids), from lifestyle_module_stats.
############################################################################
rule plot_kofam_modules:
    input:
        tsv = os.path.join(LIFESTYLE_OUTDIR, f"{LIFESTYLE_PREFIX}_all_modules.tsv"),
    output:
        pdf  = os.path.join(KOFAM_PLOT_DIR, "lifestyle_module_heatmap.pdf"),
        png  = os.path.join(KOFAM_PLOT_DIR, "lifestyle_module_heatmap.png"),
        main_copy = os.path.join(PLOT_OUTDIR, "kofam_lifestyle_module_heatmap.pdf"),
    params:
        alpha = config.get("stats_alpha", 0.05),
    threads: 1
    log:
        os.path.join(KOFAM_PLOT_DIR, "logs", "plot_kofam_modules.log"),
    conda:
        "envs/r_plots.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname {log})" "$(dirname {output.main_copy})"
        for f in {output.pdf} {output.png}; do
            Rscript scripts/gene_annotation/kofam/KEGG_modules/lifestyle_module_heatmap.R \
                "{input.tsv}" "$f" {params.alpha} 2>> {log}
        done
        cp "{output.pdf}" "{output.main_copy}"
        """

############################################################################
# Rule: plot_interpro
# Script:
#   - scripts/gene_annotation/interproscan/plot_interpro_ha_enriched.R
# Goal: HA-enriched InterPro domains per lineage (log2fc >=
#   interpro_plot_min_log2fc; BH-significant only in lineages with >=
#   interpro_plot_min_sig such domains), as category x lineage dot matrices.
#   Categories come from the curated interpro_domain_categories and
#   interpro_category_order files.
# Produces (interproscan/plots/):
#   - fig_all_domains_summary.{pdf,png}, fig_surface_convergence_summary.{pdf,png}
#   - interpro_HA_enriched_all_lineages.tsv, filtering_summary.tsv,
#     filtered/{group}_filtered.tsv, uncategorised_domains.tsv (if any)
############################################################################
rule plot_interpro:
    input:
        stats      = expand(os.path.join(INTERPRO_STATS_OUTDIR, "{group}_mannwhitney.tsv"),
                            group=INTERPRO_GROUPS),
        categories = rp(config["interpro_domain_categories"]),
        order      = rp(config["interpro_category_order"]),
    output:
        all_pdf     = os.path.join(INTERPRO_PLOT_DIR, "fig_all_domains_summary.pdf"),
        surface_pdf = os.path.join(INTERPRO_PLOT_DIR, "fig_surface_convergence_summary.pdf"),
        table       = os.path.join(INTERPRO_PLOT_DIR, "interpro_HA_enriched_all_lineages.tsv"),
        all_copy     = os.path.join(PLOT_OUTDIR, "interpro_all_domains.pdf"),
        surface_copy = os.path.join(PLOT_OUTDIR, "interpro_surface_domains.pdf"),
    params:
        stats_dir  = INTERPRO_STATS_OUTDIR,
        outdir     = INTERPRO_PLOT_DIR,
        min_log2fc = config.get("interpro_plot_min_log2fc", 2),
        min_sig    = config.get("interpro_plot_min_sig", 10),
        lineages   = " ".join(f'"{g}"' for g in sorted(INTERPRO_GROUPS)),
        allow      = "--allow-uncategorised" if config.get("interpro_plot_allow_uncategorised", True) else "",
    threads: 1
    log:
        os.path.join(INTERPRO_PLOT_DIR, "logs", "plot_interpro.log"),
    conda:
        "envs/r_plots.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname {log})" "$(dirname {output.all_copy})"
        # drop a stale list so it only exists if this run found uncategorised domains
        rm -f "{params.outdir}/uncategorised_domains.tsv"
        Rscript scripts/gene_annotation/interproscan/plot_interpro_ha_enriched.R \
            "{params.stats_dir}" "{input.categories}" "{input.order}" "{params.outdir}" \
            {params.min_log2fc} {params.min_sig} {params.lineages} {params.allow} 2> {log}
        cp "{output.all_pdf}"     "{output.all_copy}"
        cp "{output.surface_pdf}" "{output.surface_copy}"
        """

############################################################################
# Rule: plot_dbcan
# Script:
#   - scripts/gene_annotation/dbcan/plot_dbcan_ha_enriched.R
# Goal: HA-enriched CAZyme families (BH-significant with log2fc > 0, or HA
#   only in >= dbcan_plot_min_n_ha species) as a CAZy class x lineage dot
#   matrix. Also writes dbcan_ha_enriched.tsv (the families plotted).
############################################################################
rule plot_dbcan:
    input:
        stats = expand(os.path.join(DBCAN_STATS_OUTDIR, "{group}_dbcan_stats.tsv"),
                       group=DBCAN_GROUPS),
    output:
        pdf   = os.path.join(DBCAN_PLOT_DIR, "dbcan_ha_enriched.pdf"),
        png   = os.path.join(DBCAN_PLOT_DIR, "dbcan_ha_enriched.png"),
        table = os.path.join(DBCAN_PLOT_DIR, "dbcan_ha_enriched.tsv"),
        main_copy  = os.path.join(PLOT_OUTDIR, "dbcan_ha_enriched.pdf"),
    params:
        stats_dir = DBCAN_STATS_OUTDIR,
        min_n_ha  = config.get("dbcan_plot_min_n_ha", 3),
        lineages  = " ".join(f'"{g}"' for g in sorted(DBCAN_GROUPS)),
    threads: 1
    log:
        os.path.join(DBCAN_PLOT_DIR, "logs", "plot_dbcan.log"),
    conda:
        "envs/r_plots.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname {log})" "$(dirname {output.main_copy})"
        for f in {output.pdf} {output.png}; do
            Rscript scripts/gene_annotation/dbcan/plot_dbcan_ha_enriched.R \
                "{params.stats_dir}" "$f" {params.min_n_ha} {params.lineages} 2>> {log}
        done
        cp "{output.pdf}" "{output.main_copy}"
        """

############################################################################
# Rule: plot_orthogroup_volcano
# Script:
#   - scripts/comp_genomics/orthofinder/plot_orthogroup_volcano.R
# Goal: one volcano panel per lineage (log2fc vs -log10 BH p) from
#   orthogroup_stats, labelling the ortho_volcano_top_n significant
#   orthogroups per lineage. The PDF is large (one point per orthogroup);
#   the PNG opens faster.
############################################################################
rule plot_orthogroup_volcano:
    input:
        stats = expand(os.path.join(ORTHO_STATS_OUTDIR, "{group}", "{group}_orthogroups.tsv"),
                       group=ORTHO_GROUPS),
    output:
        pdf  = os.path.join(ORTHO_PLOT_DIR, "orthogroup_volcano.pdf"),
        png  = os.path.join(ORTHO_PLOT_DIR, "orthogroup_volcano.png"),
        main_copy = os.path.join(PLOT_OUTDIR, "orthogroup_volcano.pdf"),
    params:
        stats_dir = ORTHO_STATS_OUTDIR,
        alpha     = config.get("stats_alpha", 0.05),
        top_n     = config.get("ortho_volcano_top_n", 5),
        lineages  = " ".join(f'"{g}"' for g in sorted(ORTHO_GROUPS)),
    threads: 1
    log:
        os.path.join(ORTHO_PLOT_DIR, "logs", "plot_orthogroup_volcano.log"),
    conda:
        "envs/r_plots.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname {log})" "$(dirname {output.main_copy})"
        for f in {output.pdf} {output.png}; do
            Rscript scripts/comp_genomics/orthofinder/plot_orthogroup_volcano.R \
                "{params.stats_dir}" "$f" {params.alpha} {params.top_n} {params.lineages} 2>> {log}
        done
        cp "{output.pdf}" "{output.main_copy}"
        """

############################################################################
# Rule: plot_alien_hist
# Script:
#   - scripts/comp_genomics/alien/plot_alien_hist_by_group.R
# Goal: alien_score histograms per taxonomic group plus an overlay of all
#   groups, with the alien_threshold line. alien_hist_tables picks the input:
#   "clean" = {sample}_alien_ipr.tsv (what alien_sum_stats uses), "raw" =
#   the original {sample}_alien.tsv of every BUSCO-filtered sample.
# Produces (alien_out/plots/alien_histograms/):
#   - all_groups_overlay.{pdf,png}, <group>.{pdf,png},
#     alien_histogram_summary.tsv, alien_paths.txt (the tables read)
############################################################################
def alien_hist_inputs(wildcards):
    if ALIEN_HIST_TABLES == "clean":
        return [os.path.join(ALIEN_OUTDIR, s, f"{s}_alien_ipr.tsv") for s in interpro_samples(wildcards)]
    return [ALIEN_TSV(s) for s in get_filtered_samples(wildcards)]

rule plot_alien_hist:
    input:
        alien        = alien_hist_inputs,
        grouping_key = GROUPING_KEY,
    output:
        overlay = os.path.join(ALIEN_PLOT_DIR, "alien_histograms", "all_groups_overlay.pdf"),
        summary = os.path.join(ALIEN_PLOT_DIR, "alien_histograms", "alien_histogram_summary.tsv"),
        paths   = os.path.join(ALIEN_PLOT_DIR, "alien_histograms", "alien_paths.txt"),
        main_copy    = os.path.join(PLOT_OUTDIR, "alien_score_histograms.pdf"),
    params:
        outdir    = os.path.join(ALIEN_PLOT_DIR, "alien_histograms"),
        threshold = config.get("alien_threshold", 0.2),
        bins      = config.get("alien_hist_bins", 50),
    threads: 1
    log:
        os.path.join(ALIEN_PLOT_DIR, "logs", "plot_alien_hist.log"),
    conda:
        "envs/r_plots.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname {log})" "{params.outdir}" "$(dirname {output.main_copy})"
        printf '%s\n' {input.alien} > "{output.paths}"
        Rscript scripts/comp_genomics/alien/plot_alien_hist_by_group.R \
            "{output.paths}" "{input.grouping_key}" "{params.outdir}" \
            {params.threshold} {params.bins} 2> {log}
        cp "{output.overlay}" "{output.main_copy}"
        """

############################################################################
# Rules: hgt_tables_summary -> plot_hgt   (only if HGT_ENABLED)
# Scripts:
#   - scripts/comp_genomics/alien/hgt_tables_summary.py
#   - scripts/comp_genomics/alien/plot_hgt_category_matrix.R
#   - scripts/comp_genomics/alien/plot_hgt_overlap.R
# Goal: candidate HGT domains from the curated per-lineage inventories
#   (hgt_inventories) grouped into categories (hgt_theme_map), with mean HA
#   alien scores from this run's alien_sum_stats; and the pairwise overlap
#   of each lineage's candidate list (domain_level domains with mean_HA >=
#   alien_threshold and pct_HA_sig_vs_neighbors > 0; inventory IDs only for
#   hgt_inventory_only_overlap lineages), hypergeometric test + BH.
# Produces (alien_out/plots/hgt/):
#   - table_domains.tsv, table_category_summary.tsv, table_overlap.tsv,
#     table_shared_domains.tsv
#   - hgt_category_matrix.{pdf,png}, hgt_overlap.{pdf,png}
############################################################################
if HGT_ENABLED:
    rule hgt_tables_summary:
        input:
            inventories  = [rp(e["inventory"]) for e in HGT_INVENTORIES],
            domain_level = [os.path.join(ALIEN_STATS_OUTDIR, e["alien_group"],
                                         f'{e["alien_group"]}_domain_level.tsv')
                            for e in HGT_INVENTORIES],
            theme_map    = rp(config["hgt_theme_map"]),
        output:
            domains  = os.path.join(HGT_PLOT_DIR, "table_domains.tsv"),
            summary  = os.path.join(HGT_PLOT_DIR, "table_category_summary.tsv"),
            overlap  = os.path.join(HGT_PLOT_DIR, "table_overlap.tsv"),
            shared   = os.path.join(HGT_PLOT_DIR, "table_shared_domains.tsv"),
        params:
            outdir   = HGT_PLOT_DIR,
            lineages = " ".join(
                f'--lineage "{e["label"]}={rp(e["inventory"])},'
                f'{os.path.join(ALIEN_STATS_OUTDIR, e["alien_group"], e["alien_group"] + "_domain_level.tsv")}"'
                for e in HGT_INVENTORIES),
            inv_only = (("--inventory-only-overlap " + " ".join(
                            f'"{x}"' for x in config.get("hgt_inventory_only_overlap")))
                        if config.get("hgt_inventory_only_overlap") else ""),
            min_mean_ha = config.get("alien_threshold", 0.2),
        threads: 1
        log:
            os.path.join(ALIEN_PLOT_DIR, "logs", "hgt_tables_summary.log"),
        conda:
            "envs/scipy.yaml"
        shell:
            r"""
            set -euo pipefail
            mkdir -p "{params.outdir}" "$(dirname {log})"
            python3 scripts/comp_genomics/alien/hgt_tables_summary.py \
                {params.lineages} \
                --theme-map   "{input.theme_map}" \
                --min-mean-ha {params.min_mean_ha} \
                {params.inv_only} \
                --outdir      "{params.outdir}" > {log} 2>&1
            """

    rule plot_hgt:
        input:
            summary = os.path.join(HGT_PLOT_DIR, "table_category_summary.tsv"),
            overlap = os.path.join(HGT_PLOT_DIR, "table_overlap.tsv"),
            order   = rp(config["interpro_category_order"]),
        output:
            matrix_pdf   = os.path.join(HGT_PLOT_DIR, "hgt_category_matrix.pdf"),
            matrix_png   = os.path.join(HGT_PLOT_DIR, "hgt_category_matrix.png"),
            overlap_pdf  = os.path.join(HGT_PLOT_DIR, "hgt_overlap.pdf"),
            overlap_png  = os.path.join(HGT_PLOT_DIR, "hgt_overlap.png"),
            matrix_copy  = os.path.join(PLOT_OUTDIR, "hgt_category_matrix.pdf"),
            overlap_copy = os.path.join(PLOT_OUTDIR, "hgt_overlap.pdf"),
        params:
            dir = HGT_PLOT_DIR,
        threads: 1
        log:
            os.path.join(ALIEN_PLOT_DIR, "logs", "plot_hgt.log"),
        conda:
            "envs/r_plots.yaml"
        shell:
            r"""
            set -euo pipefail
            mkdir -p "$(dirname {log})" "$(dirname {output.matrix_copy})"
            for ext in pdf png; do
                Rscript scripts/comp_genomics/alien/plot_hgt_category_matrix.R \
                    "{input.summary}" "{input.order}" "{params.dir}/hgt_category_matrix.$ext" 2>> {log}
                Rscript scripts/comp_genomics/alien/plot_hgt_overlap.R \
                    "{input.overlap}" "{params.dir}/hgt_overlap.$ext" 2>> {log}
            done
            cp "{output.matrix_pdf}"  "{output.matrix_copy}"
            cp "{output.overlap_pdf}" "{output.overlap_copy}"
            """
