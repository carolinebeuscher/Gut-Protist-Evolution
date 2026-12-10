#!/bin/bash
# Runs MetaEuk easy-predict (via Apptainer) to predict genes on a single genome
# from homology to a protein database.
#
# Input:  genome FASTA (.fna), protein database, MetaEuk Apptainer image
# Output: metaeuk_out.fas (proteins), metaeuk_out.codon.fas, metaeuk_out.gff and
#         metaeuk_out.headersMap.tsv in the output directory
#
# Usage:
#     metaeuk.sh \
#         path/to/genome.fna \
#         path/to/output/directory \
#         path/to/metaeuk.sif \
#         path/to/protein_db


set -euo pipefail

# Genome file
GENOME=$1

# Output directory
OUTDIR=$2
mkdir -p "${OUTDIR}"

# MetaEuk apptainer image
METAEUK=$3

# Protein db
PROT=$4

BASENAME=$(basename "${GENOME}" .fna)

apptainer exec "${METAEUK}" \
    metaeuk easy-predict \
    "${GENOME}" \
    "${PROT}" \
    "${OUTDIR}/metaeuk_out" \
    "${OUTDIR}/tmp"

echo "MetaEuk completed for ${BASENAME}"
