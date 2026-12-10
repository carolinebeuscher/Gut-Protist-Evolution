#!/bin/bash
# Runs InterProScan on a single proteome to annotate protein domains, with
# InterPro, GO and pathway lookups.
#
# Input:  proteome FASTA (.faa), path to interproscan.sh, CPU count, temp dir
# Output: <basename>_interproscan.tsv in the output directory
#
# Usage:
#     interproscan.sh \
#         path/to/proteome.faa \
#         path/to/output/directory \
#         path/to/interproscan.sh \
#         number_of_cpus \
#         path/to/temp/directory
#
#~/shared/apps/interproscan-5.66-98.0/interproscan.sh

set -euo pipefail

#set variables
PROTEOME=$1   # Input FAA file
OUTDIR=$2     # Output directory
INTERPRO=$3   # location of interproscan.sh
CPU=$4        # number of cpus used to run
TMPDIR_IPR=$5 # temp/working directory

BASENAME=$(basename "${PROTEOME}" .faa)
mkdir -p "${OUTDIR}"
mkdir -p "${TMPDIR_IPR}"


# run InterProScan
"${INTERPRO}" \
    -exclappl ProSiteProfiles,ProSitePatterns \
    -cpu "${CPU}" \
    -iprlookup \
    -goterms \
    -pa \
    -T "${TMPDIR_IPR}" \
    -d "${OUTDIR}" \
    -f TSV \
    -i "${PROTEOME}"

# Rename to the expected output filename
mv "${OUTDIR}/${BASENAME}.faa.tsv" "${OUTDIR}/${BASENAME}_interproscan.tsv"

echo "InterProScan completed for ${BASENAME}"


