#!/usr/bin/env python
"""
Shortens MetaEuk protein FASTA headers to their first four pipe-separated
fields (Target_ID|contig|strand|score) so gene IDs stay short and consistent
across the pipeline.

Input:  MetaEuk protein FASTA (metaeuk_out.fas)
Output: FASTA with shortened headers, written to stdout

Usage:
    python reduce_metaeuk_faa_name.py metaeuk_out.fas > sample.faa

extract_gff_coords.py rebuilds this same 4-field ID from metaeuk_out.gff
"""

from Bio import SeqIO
import sys

def main(argv):
    for seq in SeqIO.parse(sys.argv[1], 'fasta'):
        newname = "|".join(seq.description.split('|')[0:4])
        sequence = str(seq.seq)
        #print(newname)
        print(">" + newname + '\n' + sequence)

if __name__ == "__main__":
    main(sys.argv)