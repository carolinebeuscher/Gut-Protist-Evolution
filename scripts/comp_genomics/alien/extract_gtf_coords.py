#!/usr/bin/env python3
"""
Extracts gene coordinates (contig, start, end, strand) from GTF files
(key "value"; attribute syntax), using the attribute that holds the
pipeline's gene ID.

Input:  text file listing GTF paths (one per sample)
Output: TSV: sample, gene_id, contig, start, end, strand (one row per gene)

Usage:
    python3 extract_gtf_coords.py \
        --gtf-list     gtf_paths.txt \
        --feature-type transcript \
        --id-attribute transcript_id \
        --output       gtf_coords.tsv

Note: 
    - Use transcript/transcript_id for EVM GTFs and CDS/protein_id for
        NCBI RefSeq-style GTFs.
    - If a gene has several matching lines, the widest span is kept.
"""

import argparse
import os
import re
import sys
from collections import defaultdict


def parse_args():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--gtf-list", required=True,
                        help="Text file with paths to GTF files (one per line, "
                             "one per sample)")
    parser.add_argument("--feature-type", default="transcript",
                        help="Column-3 feature type to read coordinates from "
                             "(default: transcript)")
    parser.add_argument("--id-attribute", default="transcript_id",
                        help="Attribute key holding the real gene ID (default: "
                             "transcript_id; use protein_id for NCBI RefSeq-style "
                             "GTFs)")
    parser.add_argument("--sample-from-filename", action="store_true", default=True,
                        help="Derive sample name from the GTF filename "
                             "(strips .ok.gtf or .gtf) — default behavior")
    parser.add_argument("--seqname-delimiter", default=None,
                        help="If the GTF's column-1 seqname is itself a compound "
                             "ID (e.g. EVM's '2D13_S37.k141_1000040', joining an "
                             "internal genome/library prefix with the real contig), "
                             "split it on this delimiter and keep only "
                             "--seqname-contig-field instead of using the raw "
                             "seqname as the contig value. Must match the "
                             "convention contig_alien_qc.py's --delimiter/"
                             "--contig-field derives from the SAME sample's "
                             "alien.tsv gene IDs, or downstream contig lookups "
                             "(contigs_to_remove.py / filter_clean_interpro.py) "
                             "will silently never match.")
    parser.add_argument("--seqname-contig-field", type=int, default=2,
                        help="1-indexed field to keep after splitting the seqname "
                             "on --seqname-delimiter (default: 2, matching EVM's "
                             "genome.contig convention)")
    parser.add_argument("--output", required=True,
                        help="Output TSV: sample\\tgene_id\\tcontig\\tstart\\tend\\tstrand")
    return parser.parse_args()


ATTR_RE = re.compile(r'(\S+)\s+"([^"]*)"')


def parse_attributes(attr_str):
    return dict(ATTR_RE.findall(attr_str))


def sample_from_path(gtf_path):
    base = os.path.basename(gtf_path)
    for suffix in (".ok.gtf", ".gtf"):
        if base.endswith(suffix):
            return base[: -len(suffix)]
    return os.path.splitext(base)[0]


def extract_coords(gtf_path, feature_type, id_attribute,
                   seqname_delimiter=None, seqname_contig_field=2):
    """Returns {gene_id: (contig, start, end, strand)}, widest span kept."""
    coords = {}
    with open(gtf_path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != feature_type:
                continue
            attrs = parse_attributes(fields[8])
            gene_id = attrs.get(id_attribute)
            if not gene_id:
                continue
            contig = fields[0]
            if seqname_delimiter:
                parts = contig.split(seqname_delimiter)
                if len(parts) >= seqname_contig_field:
                    contig = parts[seqname_contig_field - 1]
            start, end = int(fields[3]), int(fields[4])
            strand = fields[6]
            if gene_id in coords:
                _, prev_start, prev_end, _ = coords[gene_id]
                start, end = min(start, prev_start), max(end, prev_end)
            coords[gene_id] = (contig, start, end, strand)
    return coords


def main():
    args = parse_args()

    with open(args.gtf_list) as f:
        gtf_paths = [l.strip() for l in f if l.strip()]

    with open(args.output, "w") as out:
        out.write("sample\tgene_id\tcontig\tstart\tend\tstrand\n")
        total = 0
        for gtf_path in gtf_paths:
            if not os.path.exists(gtf_path):
                print(f"WARNING: {gtf_path} not found — skipping", file=sys.stderr)
                continue
            sample = sample_from_path(gtf_path)
            coords = extract_coords(gtf_path, args.feature_type, args.id_attribute,
                                    args.seqname_delimiter, args.seqname_contig_field)
            print(f"  {sample}: {len(coords)} gene(s) from {gtf_path}", file=sys.stderr)
            for gene_id, (contig, start, end, strand) in coords.items():
                out.write(f"{sample}\t{gene_id}\t{contig}\t{start}\t{end}\t{strand}\n")
                total += 1

    print(f"\nDone. {total} gene coordinate(s) -> {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
