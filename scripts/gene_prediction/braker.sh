#!/bin/bash
# Runs BRAKER3 (via Apptainer) to predict genes on a single genome, using a
# protein database as homology evidence.
#
# Input:  genome FASTA (.fna), protein database, BRAKER Apptainer image
# Output: BRAKER results in the output directory (braker.gtf, braker.aa,
#         braker.codingseq, ...) plus an augustus_config/ folder
#
# Usage:
#     braker.sh \
#         path/to/genome.fna \
#         path/to/output/directory \
#         path/to/braker.sif \
#         path/to/protein_db \
#         [species_name] \
#         [min_contig]



GENOME=$1           # Genome file
OUTDIR=$2           # Output directory
BRAKER=$3           # Braker apptainer image
PROT=$4             # Protein db
SPECIES=${5:-""}    # Optional existing species 
    #--species=tetrahymena
MIN_CONTIG=${6:-10000}   # Ignore contigs shorter than this (bp)
BASENAME=$(basename "${GENOME}" .fna)   #basename of sample

mkdir -p "${OUTDIR}"

# Augustus Config directory
export AUGUSTUS_CONFIG_PATH="${OUTDIR}/augustus_config"
mkdir -p "${AUGUSTUS_CONFIG_PATH}"

# Execute braker
[ -z "$SPECIES" ] && SPECIES="Sp_${BASENAME}"

apptainer exec "${BRAKER}" braker.pl \
    --genome="${GENOME}" \
    --prot_seq="${PROT}" \
    --workingdir="${OUTDIR}" \
    --threads="${SLURM_CPUS_PER_TASK:-1}" \
    --min_contig="${MIN_CONTIG}" \
    --species="${SPECIES}" \
    --useexisting \
    --AUGUSTUS_CONFIG_PATH="${AUGUSTUS_CONFIG_PATH}"


echo "BRAKER completed for ${BASENAME}"
