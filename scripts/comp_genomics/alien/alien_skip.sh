#!/bin/bash
# Runs alien_index_multiskip.py on one sample's DIAMOND results.
#
# Input:  DIAMOND self (_BS.out) and database (_BN.out) results from
#         diamond.sh, recipient taxid, taxids to skip, ete3 taxa.sqlite
# Output: <outdir>/<basename>/<basename>_alien.tsv
#
# Usage:
#     alien_skip.sh \
#         path/to/output/directory \
#         path/to/alien_index_multiskip.py \
#         path/to/sample_BS.out \
#         path/to/sample_BN.out \
#         recipient_taxid \
#         skip_taxids \
#         path/to/taxa.sqlite
#
# Recipient is usually 2759 (Eukaryota); skip_taxids is comma-separated.


set -euo pipefail

#need env with ete3, python, and diamond

#set variables
OUTDIR=$1       # Output directory
ALIEN=$2        # location of alien_index_multiskip.py
BS=$3           # blast output against self 
BN=$4           # blast output against others
RECIPIENT=$5    #NCBI taxonomy ID of the recipient/focal group (-r); 2759 for eukaryotes
SKIP=$6         #skipped taxon #5741,42740,163343,555406,2611341,5794
SQLITE=$7       #path to sqlite taxa db 

BASENAME=$(basename "${BN}" _BN.out)
mkdir -p "${OUTDIR}"

#run alien
python "${ALIEN}" \
    -bs "${BS}" \
    -bn "${BN}" \
    -r "${RECIPIENT}" \
    -s "${SKIP}" \
    -t "${SQLITE}" \
    -o "${OUTDIR}/${BASENAME}/${BASENAME}"_alien.tsv


echo "Alien completed for ${BASENAME}"
