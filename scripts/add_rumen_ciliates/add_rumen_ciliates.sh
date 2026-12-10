#!/bin/bash
# Adds the rumen ciliate genomes (RCG_450) from Xie et al. 2026 to the
# project: downloads them, keeps one representative genome per species,
# gives each a sample ID, adds them to sample_key.tsv and grouping_key.tsv,
# and copies their proteomes and gene coordinates into the Snakemake folders.
#
# Input:  figshare article 27229761 (RCG_450.pep.zip, RCG_450.gtf.zip) and
#         RCG_450_summary.xlsx from CNCB (both downloaded here);
#         sample_key.tsv, grouping_key.tsv, HA.txt and aerobic.txt in INPUT_DIR
# Output: updated sample_key.tsv, grouping_key.tsv and species.txt in
#         INPUT_DIR; {sample_id}.faa in PRO_DIR; {sample_id}.gtf in GTF_DIR
#
# Usage:
#     conda env create -f add_rumen_ciliates.yaml
#     conda activate add_rumen_ciliates
#     bash add_rumen_ciliates.sh                    # all steps
#     bash add_rumen_ciliates.sh filter copy_faa    # only these, in this order
#
# Paths below can be overridden with environment variables (e.g. BASE=...).
# The first run saves og_sample_key.tsv and og_grouping_key.tsv, and every
# rerun rebuilds from them, so the new genomes are never added twice.
#

set -euo pipefail

##### Paths ####
BASE=${BASE:-/$HOME/shared/data_swap_tmp/caroline/add_rumen_ciliates}
SNAKE_DIR=${SNAKE_DIR:-$HOME/shared/data_swap_tmp/caroline/snakemake}

DOWNLOAD_DIR=${DOWNLOAD_DIR:-$BASE/ciliates_download}
FAA_SOURCE_DIR=${FAA_SOURCE_DIR:-$DOWNLOAD_DIR/RCG_450.pep}   # made by the unzip
INPUT_DIR=${INPUT_DIR:-$BASE/input}
PRO_DIR=${PRO_DIR:-$SNAKE_DIR/fastas/faa_cil}
SCRIPT_DIR=${SCRIPT_DIR:-$BASE/scripts}

FIGSHARE_ARTICLE=${FIGSHARE_ARTICLE:-27229761}
PEP_ZIP=${PEP_ZIP:-RCG_450.pep.zip}
GTF_ZIP=${GTF_ZIP:-RCG_450.gtf.zip}
# genome summary sheet (from CNCB, not figshare)
SUMMARY_URL=${SUMMARY_URL:-https://download.cncb.ac.cn/bigd/RCG/RCG_450_summary.xlsx}

# gene coordinates
GTF_RAW_DIR=${GTF_RAW_DIR:-$SNAKE_DIR/input_files/coordinates/gtf/ciliate_gtf/dec8}
GTF_DIR=${GTF_DIR:-$SNAKE_DIR/input_files/coordinates/gtf/ciliate_gtf/dec8/final}


# input_files 
SUMMARY_XLSX=$INPUT_DIR/RCG_450_summary.xlsx
SAMPLE_KEY=$INPUT_DIR/sample_key.tsv
GROUPING_KEY=$INPUT_DIR/grouping_key.tsv
HA_LIST=$INPUT_DIR/HA.txt
AEROBIC_LIST=$INPUT_DIR/aerobic.txt
SPECIES_LIST=$INPUT_DIR/species.txt

# originals, saved once and never overwritten
OG_SAMPLE_KEY=$INPUT_DIR/og_sample_key.tsv
OG_GROUPING_KEY=$INPUT_DIR/og_grouping_key.tsv

# intermediate files
REP_XLSX=$INPUT_DIR/rep_RCG_450_summary.xlsx
NEW_SAMPLE_ROWS=$INPUT_DIR/sample_species_key.tsv        # sample_id \t species
RENAME_MAP=$INPUT_DIR/genomename_sampleid_key.tsv        # original_name \t new_sample_id
RENAMED_XLSX=$INPUT_DIR/new_RCG_450_summary.xlsx
NEW_GROUPINGS=$INPUT_DIR/new_groupings.tsv

# logging functions
log() { echo "[$(date '+%F %T')] $*" >&2; }
die() { echo "ERROR: $*" >&2; exit 1; }
need_file() { [ -s "$1" ] || die "$1 is missing or empty${2:+ — $2}"; }

########### Steps ##########
step_download() {
    # download all figshare files into DOWNLOAD_DIR
    log "Downloading figshare article $FIGSHARE_ARTICLE -> $DOWNLOAD_DIR"
    mkdir -p "$DOWNLOAD_DIR"
    curl -sf "https://api.figshare.com/v2/articles/$FIGSHARE_ARTICLE/files" \
        | python3 -c '
import json, sys
for f in json.load(sys.stdin):
    print(f["download_url"], f["name"])' \
        | while read -r url name; do
            log "  $name"
            wget -q -c -O "$DOWNLOAD_DIR/$name" "$url"
        done
}

step_summary() {
    # download RCG_450_summary.xlsx from CNCB into INPUT_DIR
    if [ -s "$SUMMARY_XLSX" ]; then
        log "Summary: $SUMMARY_XLSX already exists — skipping"
        return
    fi
    log "Downloading $(basename "$SUMMARY_XLSX") -> $INPUT_DIR"
    mkdir -p "$INPUT_DIR"
    curl -fsSL --retry 3 --retry-delay 5 -o "$SUMMARY_XLSX" "$SUMMARY_URL" \
        || { rm -f "$SUMMARY_XLSX"; die "could not download $SUMMARY_URL"; }
    need_file "$SUMMARY_XLSX"
}

step_unzip() {
    # unzip the RCG_450.pep.zip file into FAA_SOURCE_DIR
    if [ -d "$FAA_SOURCE_DIR" ]; then
        log "Unzip: $FAA_SOURCE_DIR already exists — skipping"
        return
    fi
    log "Unzipping $PEP_ZIP"
    unzip -q -o "$DOWNLOAD_DIR/$PEP_ZIP" -d "$DOWNLOAD_DIR"
    [ -d "$FAA_SOURCE_DIR" ] || die "unzip did not create $FAA_SOURCE_DIR — set FAA_SOURCE_DIR to the folder it made"
}

step_gtf() {
    # copy RCG_450.gtf.zip (fetched by the download step) into GTF_RAW_DIR
    # and unzip it there
    need_file "$DOWNLOAD_DIR/$GTF_ZIP" "run the download step first"
    mkdir -p "$GTF_RAW_DIR"
    log "GTF: copying $GTF_ZIP -> $GTF_RAW_DIR"
    cp "$DOWNLOAD_DIR/$GTF_ZIP" "$GTF_RAW_DIR/"
    log "  unzipping $GTF_ZIP"
    unzip -q -o "$GTF_RAW_DIR/$GTF_ZIP" -d "$GTF_RAW_DIR"
    log "  $(find "$GTF_RAW_DIR" -type f -name '*.gtf' | wc -l | tr -d ' ') .gtf files in $GTF_RAW_DIR"
}

step_rename_faa() {
    # rename *.ok.pep to *.faa
    # replace "_" with "-" in file names
    log "Renaming *.ok.pep to *.faa and '_' to '-' in $FAA_SOURCE_DIR"
    [ -d "$FAA_SOURCE_DIR" ] || die "$FAA_SOURCE_DIR not found — run the unzip step first"
    shopt -s nullglob
    for f in "$FAA_SOURCE_DIR"/*.ok.pep; do
        mv "$f" "${f%.ok.pep}.faa"
    done
    for f in "$FAA_SOURCE_DIR"/*.faa; do
        dir=$(dirname "$f"); base=$(basename "$f")
        new=${base//_/-}
        [ "$base" != "$new" ] && mv "$f" "$dir/$new"
    done
    shopt -u nullglob
    log "  $(ls "$FAA_SOURCE_DIR"/*.faa 2>/dev/null | wc -l | tr -d ' ') .faa files"
}

step_filter() {
    # filter the summary sheet to keep one representative genome per species
    need_file "$SUMMARY_XLSX" "download it or copy it into $INPUT_DIR"
    log "Keeping one representative genome per species"
    # Calls filter_genomes.py, which:
    #   - keeps the rows marked "Yes" in "Representative genome for each species"
    #   - saves the new summary sheet as rep_RCG_450_summary.xlsx
    python3 "$SCRIPT_DIR/filter_genomes.py" "$SUMMARY_XLSX" "$REP_XLSX"
}

step_sample_ids() {
    # generate sample ids for the representative genomes
    need_file "$REP_XLSX" "run the filter step first"
    # save the original sample key once, and always generate codes against it
    [ -s "$OG_SAMPLE_KEY" ] || { need_file "$SAMPLE_KEY"; cp "$SAMPLE_KEY" "$OG_SAMPLE_KEY"; log "  saved $OG_SAMPLE_KEY"; }
    log "Generating sample ids"
    # Calls generate_sample_ids.py, which:
    #   - generates a short code for each new genome (e.g. Darum)
    #   - saves a new sample-species key (sample_id \t species) for
    #     the new genomes, for use in the next step
    #   - saves a rename map (original_name \t new_sample_id) for the
    #     new genomes, for use in the next step
    python3 "$SCRIPT_DIR/generate_sample_ids.py" \
        "$REP_XLSX" \
        "$OG_SAMPLE_KEY" \
        "$NEW_SAMPLE_ROWS" \
        "$RENAME_MAP"
}

step_sample_key() {
    # rebuild sample_key.tsv = original + new rows
    need_file "$OG_SAMPLE_KEY"; need_file "$NEW_SAMPLE_ROWS"
    log "Rebuilding $SAMPLE_KEY = original + $(wc -l < "$NEW_SAMPLE_ROWS" | tr -d ' ') new rows"
    cat "$OG_SAMPLE_KEY" "$NEW_SAMPLE_ROWS" > "$SAMPLE_KEY"
}

step_rename_xlsx() {
    # rename the genomes in the summary sheet to sample ids
    need_file "$REP_XLSX"; need_file "$RENAME_MAP"
    log "Renaming genomes in the summary sheet to sample ids"
    # calls rename_xlsx_genomes.py, which:
    #   - renames the "Genome name" column in the summary sheet to sample_id
    #   - saves the renamed summary sheet as new_RCG_450_summary.xlsx
    python3 "$SCRIPT_DIR/rename_xlsx_genomes.py" "$REP_XLSX" "$RENAME_MAP" "$RENAMED_XLSX"
}

step_taxonomy() {
    # parse the renamed summary sheet to get GTDB taxonomy into grouping-key columns
    need_file "$RENAMED_XLSX"
    log "Parsing taxonomy into grouping-key columns"
    # calls parse_genome_xlsx.py, which:
    #   - parses the renamed summary sheet to get GTDB taxonomy into grouping-key columns
    #   - saves the new grouping-key rows as new_groupings.tsv
    python3 "$SCRIPT_DIR/parse_genome_xlsx.py" "$RENAMED_XLSX" "$NEW_GROUPINGS"
}

step_grouping_key() {
    # rebuild grouping_key.tsv = original + new rows
    [ -s "$OG_GROUPING_KEY" ] || { need_file "$GROUPING_KEY"; cp "$GROUPING_KEY" "$OG_GROUPING_KEY"; log "  saved $OG_GROUPING_KEY"; }
    need_file "$NEW_GROUPINGS"; need_file "$HA_LIST"; need_file "$AEROBIC_LIST"
    log "Rebuilding $GROUPING_KEY = original + new genomes"
    # calls combine_taxonomy.py, which:
    #   - combines the original grouping_key.tsv with the new grouping rows
    #   - saves the combined grouping_key.tsv
    python3 "$SCRIPT_DIR/combine_taxonomy.py" \
        "$OG_GROUPING_KEY" \
        "$NEW_GROUPINGS" \
        "$HA_LIST" \
        "$AEROBIC_LIST" \
        "$GROUPING_KEY"
}

step_species() {
    # make a species list (column 2 of grouping_key.tsv, no header)
    need_file "$GROUPING_KEY"
    tail -n +2 "$GROUPING_KEY" | cut -f 2 > "$SPECIES_LIST"
    log "Wrote $(wc -l < "$SPECIES_LIST" | tr -d ' ') species -> $SPECIES_LIST"
}

step_copy_faa() {
    # copy the representative .faa files into PRO_DIR as {sample_id}.faa
    mkdir -p "$PRO_DIR"
    need_file "$RENAME_MAP"
    [ -d "$FAA_SOURCE_DIR" ] || die "$FAA_SOURCE_DIR not found"
    log "Copying representative .faa files -> $PRO_DIR as {sample_id}.faa"
    python3 "$SCRIPT_DIR/rename_faa.py" "$RENAME_MAP" "$FAA_SOURCE_DIR" "$PRO_DIR"
}

step_drop_dupes() {
    # combine_taxonomy.py drops a new genome when its species already has a
    # row in the old grouping_key (the old entry wins). Remove the copied .faa
    # for every new sample_id (from this run's rename map) that is not in the
    # final grouping_key.tsv. Other files in PRO_DIR are never touched.
    need_file "$RENAME_MAP"; need_file "$GROUPING_KEY"
    local n=0 kept
    kept=$(tail -n +2 "$GROUPING_KEY" | cut -f 1)
    while IFS=$'\t' read -r _ new_id; do
        [ -n "$new_id" ] || continue
        if ! grep -qxF -- "$new_id" <<< "$kept" && [ -f "$PRO_DIR/$new_id.faa" ]; then
            rm "$PRO_DIR/$new_id.faa"
            log "  removed $new_id.faa (species already in grouping_key)"
            n=$((n+1))
        fi
    done < <(tail -n +2 "$RENAME_MAP")
    log "Removed $n duplicate-species .faa file(s)"
}

step_copy_gtf() {
    # copy the .gtf of every new genome kept in grouping_key.tsv to
    # GTF_DIR/{sample_id}.gtf. Searches all of GTF_RAW_DIR for <name>.gtf or
    # <name>.ok.gtf, trying the name as-is and with "_" <-> "-".
    need_file "$RENAME_MAP"; need_file "$GROUPING_KEY"
    [ -d "$GTF_RAW_DIR" ] || die "$GTF_RAW_DIR not found — run the gtf step first"
    mkdir -p "$GTF_DIR"
    local kept n=0 missing=0 orig new_id src cand
    kept=$(tail -n +2 "$GROUPING_KEY" | cut -f 1)
    while IFS=$'\t' read -r orig new_id; do
        [ -n "$new_id" ] || continue
        grep -qxF -- "$new_id" <<< "$kept" || continue   # dropped duplicate species
        src=""
        for cand in "$orig" "${orig//_/-}" "${orig//-/_}"; do
            src=$(find "$GTF_RAW_DIR" -type f \( -name "$cand.gtf" -o -name "$cand.ok.gtf" \) | head -n 1)
            [ -n "$src" ] && break
        done
        if [ -z "$src" ]; then
            log "  WARNING: no .gtf found for $orig ($new_id)"
            missing=$((missing+1))
            continue
        fi
        cp "$src" "$GTF_DIR/$new_id.gtf"
        n=$((n+1))
    done < <(tail -n +2 "$RENAME_MAP")
    log "Copied $n .gtf file(s) -> $GTF_DIR as {sample_id}.gtf ($missing missing)"
}

ALL_STEPS=(download summary unzip rename_faa gtf filter sample_ids sample_key rename_xlsx
           taxonomy grouping_key species copy_faa drop_dupes copy_gtf)

####### Run #######
python3 -c "import pandas, openpyxl" 2>/dev/null \
    || die "python3 needs pandas and openpyxl (pip install pandas openpyxl)"

STEPS=("$@")
[ ${#STEPS[@]} -eq 0 ] && STEPS=("${ALL_STEPS[@]}")
for s in "${STEPS[@]}"; do
    declare -F "step_$s" >/dev/null || die "unknown step '$s' (steps: ${ALL_STEPS[*]})"
done

log "Scripts: $SCRIPT_DIR"
log "Input files: $INPUT_DIR"
for s in "${STEPS[@]}"; do
    log "── $s ──"
    "step_$s"
done
log "Done."
