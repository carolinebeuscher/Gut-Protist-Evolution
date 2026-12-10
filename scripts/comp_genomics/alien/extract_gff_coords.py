#!/usr/bin/env python3
"""
Extracts gene coordinates (contig, start, end, strand) from MetaEuk
metaeuk_out.gff files, rebuilding the pipe-delimited gene ID
(Target_ID|contig|strand|score) used in the .faa headers.

Input:  text file listing metaeuk_out.gff paths (one per sample)
Output: TSV: sample, gene_id, contig, start, end, strand (one row per gene)

Usage:
    python3 extract_gff_coords.py \
        --gff-list metaeuk_gff_paths.txt \
        --output   metaeuk_coords.tsv

The sample name is the parent folder of each path's metaeuk/ directory (e.g.
.../Darum/metaeuk/metaeuk_out.gff -> Darum). 
"""

import argparse
import os
import re
import sys


def parse_args():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--gff-list", required=True,
                        help="Text file with paths to metaeuk_out.gff files "
                             "(one per line). Sample name is taken from the "
                             "parent directory of each path, e.g. "
                             ".../gene_prediction/Darum/metaeuk/metaeuk_out.gff "
                             "-> sample 'Darum'")
    parser.add_argument("--output", required=True,
                        help="Output TSV: sample\\tgene_id\\tcontig\\tstart\\tend\\tstrand")
    return parser.parse_args()


ATTR_RE = re.compile(r'([^=;\s]+)=([^;]*)')


def parse_gff_attributes(attr_str):
    return dict(ATTR_RE.findall(attr_str))


def sample_from_path(gff_path):
    # .../gene_prediction/{sample}/metaeuk/metaeuk_out.gff
    parts = os.path.normpath(gff_path).split(os.sep)
    try:
        idx = parts.index("metaeuk")
        return parts[idx - 1]
    except (ValueError, IndexError):
        return os.path.basename(os.path.dirname(os.path.dirname(gff_path)))


def extract_coords(gff_path):
    """Returns {reconstructed_gene_id: (contig, start, end, strand)}."""
    coords = {}
    with open(gff_path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            seqname, _source, _ftype, start, end, score, strand = fields[0:7]
            attrs = parse_gff_attributes(fields[8])
            target_id = attrs.get("Target_ID")
            if not target_id:
                continue
            gene_id = f"{target_id}|{seqname}|{strand}|{score}"
            start, end = int(start), int(end)
            if gene_id in coords:
                _, prev_start, prev_end, _ = coords[gene_id]
                start, end = min(start, prev_start), max(end, prev_end)
            coords[gene_id] = (seqname, start, end, strand)
    return coords


def main():
    args = parse_args()

    with open(args.gff_list) as f:
        gff_paths = [l.strip() for l in f if l.strip()]

    with open(args.output, "w") as out:
        out.write("sample\tgene_id\tcontig\tstart\tend\tstrand\n")
        total = 0
        for gff_path in gff_paths:
            if not os.path.exists(gff_path):
                print(f"WARNING: {gff_path} not found — skipping", file=sys.stderr)
                continue
            sample = sample_from_path(gff_path)
            coords = extract_coords(gff_path)
            print(f"  {sample}: {len(coords)} gene(s) from {gff_path}", file=sys.stderr)
            for gene_id, (contig, start, end, strand) in coords.items():
                out.write(f"{sample}\t{gene_id}\t{contig}\t{start}\t{end}\t{strand}\n")
                total += 1

    print(f"\nDone. {total} gene coordinate(s) -> {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
