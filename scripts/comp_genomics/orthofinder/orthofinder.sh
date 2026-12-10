#!/bin/bash
#Runs Orthofinder for comparative genomics on a directory of fasta files.
#Flags: 
#    -S: use diamond blast 
#    -og: stop the analysis immediately after inferring orthogroups 
#    -b: add mode, use previous results dir to avoid recomputing everything
#
# Input:  directory of proteome FASTA files (.faa); optional previous
#         Results_* directory
# Output: <outdir>/Results_here/ (Orthogroups.tsv, Orthogroups.GeneCount.tsv,
#         ...)
#
#Usage: orthofinder.sh \
#    path/to/proteome.faa \
#    path/to/outdir \
#    number/of/threads \
#    path/to/previous/results/dir

#need orthofinder in env

set -euo pipefail

#set variables
PROTEOME_DIR=$1   # path to faa directory
OUTDIR=$2
THREADS=${3:-${SLURM_CPUS_PER_TASK:-3}}
PREV_RESULTS=${4:-""}   # optional: path to a previous Results_* directory

# Execute program
if [ -z "$PREV_RESULTS" ]; then
    orthofinder \
        -S diamond \
        -og \
        -f "${PROTEOME_DIR}" \
        -o "${OUTDIR}" \
	-n "here" \
        -t "${THREADS}" \
        -a 6
else
    # -b: pass in previous results dir so OrthoFinder only recomputes
    # what's needed for the new samples.
    # OrthoFinder rejects -o outright whenever -b is used (even together
    # with -f): "ERROR: Incompatible arguments, -o (non-default output
    # directory) can only be used with a new OrthoFinder run using option
    # -f". Without -o, add-mode results land under
    # <PROTEOME_DIR>/OrthoFinder/Results_<name> — let it write there, then
    # move that into the stable OUTDIR/Results_here location afterward.
    RESULTS_PARENT="${PROTEOME_DIR}/OrthoFinder"
    rm -rf "${RESULTS_PARENT}/Results_here"

    orthofinder \
        -f "${PROTEOME_DIR}" \
        -b "${PREV_RESULTS}" \
	-n "here" \
        -t "${THREADS}" \
        -a 6

    if [ ! -d "${RESULTS_PARENT}/Results_here" ]; then
        echo "ERROR: expected OrthoFinder to write ${RESULTS_PARENT}/Results_here"
        echo "Contents of ${RESULTS_PARENT}:"
        ls -la "${RESULTS_PARENT}" 2>&1 || echo "  (directory does not exist)"
        exit 1
    fi

    rm -rf "${OUTDIR}/Results_here"
    mv "${RESULTS_PARENT}/Results_here" "${OUTDIR}/Results_here"
    rm -rf "${RESULTS_PARENT}"
fi

echo "Orthofinder completed."





