#!/usr/bin/env python3
"""
Extracts gene coordinates (contig, start, end, strand) from GFF3 files
(key=value; attribute syntax), using the attribute that holds the pipeline's
gene ID.

Input:  text file listing GFF3 paths (one per sample)
Output: TSV: sample, gene_id, contig, start, end, strand (one row per gene)

Usage:
    python3 extract_gff3_coords.py \
        --gff-list     gff3_paths.txt \
        --feature-type CDS \
        --id-attribute protein_id \
        --output       gff3_coords.tsv \
        [--strip-prefix cds-] [--prefix-sample]

Not for MetaEuk GFFs (use extract_gff_coords.py). 
--strip-prefix removes NCBI prefixes like "cds-"
"""

import argparse
import os
import re
import sys
from urllib.parse import unquote


def parse_args():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--gff-list", required=True,
                        help="Text file with paths to GFF3 files (one per line, "
                             "one per sample)")
    parser.add_argument("--feature-type", default="mRNA",
                        help="Column-3 feature type to read coordinates from "
                             "(default: mRNA)")
    parser.add_argument("--id-attribute", default="ID",
                        help="Attribute key holding the real gene ID (default: "
                             "ID; use protein_id for NCBI-style GFF3 where the "
                             "real ID is only present on CDS lines)")
    parser.add_argument("--strip-prefix", default=None,
                        help="If the ID attribute has a common prefix not "
                             "present in the gene IDs used elsewhere in the "
                             "pipeline (e.g. GFF3's 'cds-'/'rna-'/'gene-' "
                             "convention), strip it, e.g. --strip-prefix cds-")
    parser.add_argument("--prefix-sample", action="store_true",
                        help="Prepend '{sample}_' to every extracted gene ID. "
                             "Some annotation sources use a bare gene-model ID "
                             "(e.g. 'g1.t1') in the GFF3 itself but the real ID "
                             "used elsewhere in the pipeline (alien.tsv query, "
                             "interprosum.tsv Gene column) has the sample name "
                             "baked in (e.g. 'Phom_g1.t1') — check the actual "
                             "convention for this sample before using this flag")
    parser.add_argument("--seqname-delimiter", default=None,
                        help="Same as extract_gtf_coords.py: if column-1 seqname "
                             "is itself a compound ID, split it on this delimiter "
                             "and keep only --seqname-contig-field instead of "
                             "using the raw seqname as the contig value")
    parser.add_argument("--seqname-contig-field", type=int, default=2,
                        help="1-indexed field to keep after splitting the seqname "
                             "on --seqname-delimiter (default: 2)")
    parser.add_argument("--output", required=True,
                        help="Output TSV: sample\\tgene_id\\tcontig\\tstart\\tend\\tstrand")
    return parser.parse_args()


ATTR_RE = re.compile(r'([^=;\s]+)=([^;]*)')


def parse_attributes(attr_str):
    return {k: unquote(v) for k, v in ATTR_RE.findall(attr_str)}


def sample_from_path(gff_path):
    base = os.path.basename(gff_path)
    for suffix in (".gff3", ".gff"):
        if base.endswith(suffix):
            return base[: -len(suffix)]
    return os.path.splitext(base)[0]


def extract_coords(gff_path, feature_type, id_attribute, strip_prefix=None,
                   seqname_delimiter=None, seqname_contig_field=2):
    """Returns {gene_id: (contig, start, end, strand)}, widest span kept."""
    coords = {}
    with open(gff_path) as f:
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
            if strip_prefix and gene_id.startswith(strip_prefix):
                gene_id = gene_id[len(strip_prefix):]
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
            coords = extract_coords(gff_path, args.feature_type, args.id_attribute,
                                    args.strip_prefix, args.seqname_delimiter,
                                    args.seqname_contig_field)
            print(f"  {sample}: {len(coords)} gene(s) from {gff_path}", file=sys.stderr)
            for gene_id, (contig, start, end, strand) in coords.items():
                out_gene_id = f"{sample}_{gene_id}" if args.prefix_sample else gene_id
                out.write(f"{sample}\t{out_gene_id}\t{contig}\t{start}\t{end}\t{strand}\n")
                total += 1

    print(f"\nDone. {total} gene coordinate(s) -> {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
