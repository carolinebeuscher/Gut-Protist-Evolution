#!/usr/bin/env python3
"""
Pulls the full InterProScan summary row for every gene in a set of target
orthogroups, so you can see what the genes in those orthogroups are.

Input:  text file of target orthogroup IDs (select_target_orthogroups.py),
        Orthogroups.tsv (OrthoFinder), list of per-sample *_interprosum.tsv
        paths
Output: one TSV, one row per (orthogroup, sample, gene) with that gene's
        InterProScan columns

Usage:
    python3 pull_all_annots.py \
        --orthogroups-file  target_orthogroups.txt \
        --orthogroups       Orthogroups.tsv \
        --interpro-tsv-list clean_interprosum_tsv_paths.txt \
        --output            annots_in_orthogroups.tsv

No domain filtering is done: every gene is reported, with or without domains.
"""

import argparse
import csv
import os
import sys
from collections import defaultdict

# Orthogroups.tsv's per-species gene-list cells can exceed the csv module's
# default 131072-byte field limit for large multi-copy orthogroups — raise
# it as high as this platform allows
_maxint = sys.maxsize
while True:
    try:
        csv.field_size_limit(_maxint)
        break
    except OverflowError:
        _maxint = int(_maxint / 10)


def parse_args():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--orthogroups-file", required=True,
                        help="Text file of target orthogroup IDs, one per "
                             "line (e.g. picked from orthogroup_stats.py output)")
    parser.add_argument("--orthogroups", required=True,
                        help="Orthogroups.tsv (gene-level membership) from OrthoFinder")
    parser.add_argument("--interpro-tsv-list", required=True,
                        help="Text file with paths to (ideally clean/filtered) "
                             "{sample}_interprosum.tsv files, one per line — "
                             "same convention as alien_sum_stats.py's "
                             "--interpro-tsv-list")
    parser.add_argument("--output", required=True,
                        help="Output TSV path")
    return parser.parse_args()


def sample_name_from_path(path, suffixes):
    base = os.path.basename(path)
    for suffix in suffixes:
        if base.endswith(suffix):
            return base[: -len(suffix)]
    return base


def load_target_orthogroups(path):
    with open(path) as f:
        return {line.strip() for line in f if line.strip() and not line.startswith("#")}


def load_orthogroup_genes(orthogroups_path, target_ogs):
    """
    Scan Orthogroups.tsv for the target orthogroups only.
    Returns:
      gene_to_og    : {(sample, gene): orthogroup_id}
      genes_by_sample : {sample: set(genes)}
      found_ogs     : set of target orthogroups actually found in the file
    """
    gene_to_og      = {}
    genes_by_sample = defaultdict(set)
    found_ogs       = set()

    with open(orthogroups_path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        species_cols = [c for c in (reader.fieldnames or []) if c != "Orthogroup"]
        for row in reader:
            og = row["Orthogroup"].strip()
            if og not in target_ogs:
                continue
            found_ogs.add(og)
            for sample in species_cols:
                cell = row.get(sample, "") or ""
                for gene in cell.split(","):
                    gene = gene.strip()
                    if gene:
                        gene_to_og[(sample, gene)] = og
                        genes_by_sample[sample].add(gene)

    return gene_to_og, genes_by_sample, found_ogs


def main():
    args = parse_args()

    print(f"Loading target orthogroups from {args.orthogroups_file}...", file=sys.stderr)
    target_ogs = load_target_orthogroups(args.orthogroups_file)
    print(f"  {len(target_ogs)} orthogroup(s) loaded", file=sys.stderr)

    print(f"Scanning {args.orthogroups} for genes in target orthogroups...", file=sys.stderr)
    gene_to_og, genes_by_sample, found_ogs = load_orthogroup_genes(args.orthogroups, target_ogs)
    print(f"  {len(gene_to_og)} gene(s) across {len(found_ogs)}/{len(target_ogs)} "
          f"target orthogroup(s), {len(genes_by_sample)} sample(s) involved",
          file=sys.stderr)

    missing_ogs = sorted(target_ogs - found_ogs)
    if missing_ogs:
        print(f"WARNING: {len(missing_ogs)} target orthogroup(s) not found in "
              f"{args.orthogroups}: {missing_ogs}", file=sys.stderr)

    print(f"Loading InterProScan TSV paths from {args.interpro_tsv_list}...", file=sys.stderr)
    with open(args.interpro_tsv_list) as f:
        tsv_paths = [l.strip() for l in f if l.strip()]
    path_by_sample = {}
    for tsv_path in tsv_paths:
        sample = sample_name_from_path(
            tsv_path, ("_interprosum.clean.tsv", "_interprosum.tsv"))
        path_by_sample[sample] = tsv_path
    print(f"  {len(path_by_sample)} sample path(s) loaded", file=sys.stderr)

    out_rows = []
    og_gene_count = defaultdict(int)
    genes_found = set()
    missing_interpro_samples = []
    evidence_cols = None  # fixed by the first sample's header; later samples
                          # are padded/truncated to match if theirs differs

    for sample in sorted(genes_by_sample):
        interpro_path = path_by_sample.get(sample)
        if interpro_path is None or not os.path.exists(interpro_path):
            missing_interpro_samples.append(sample)
            continue

        with open(interpro_path) as f:
            reader = csv.reader(f, delimiter="\t")
            header = next(reader, None)
            if header is None:
                continue
            if evidence_cols is None:
                evidence_cols = header[1:]  # everything after Gene, fixes output width

            sample_genes = genes_by_sample[sample]
            for row in reader:
                if not row:
                    continue
                gene = row[0].strip()
                if gene not in sample_genes:
                    continue

                og = gene_to_og[(sample, gene)]
                evidence_vals = (row[1:] + [""] * len(evidence_cols))[:len(evidence_cols)]
                out_rows.append([og, sample, gene] + evidence_vals)
                og_gene_count[og] += 1
                genes_found.add((sample, gene))

    if missing_interpro_samples:
        print(f"WARNING: no matching path in {args.interpro_tsv_list} (or the "
              f"path doesn't exist) for {len(missing_interpro_samples)} "
              f"sample(s): {sorted(missing_interpro_samples)}", file=sys.stderr)

    genes_not_found = sorted(gene_to_og.keys() - genes_found)
    if genes_not_found:
        print(f"WARNING: {len(genes_not_found)} gene(s) in target orthogroups "
              f"had no row in their sample's InterProScan TSV (gene not "
              f"annotated, or that sample's TSV was missing/unreadable)",
              file=sys.stderr)

    zero_gene_ogs = sorted(og for og in found_ogs if og_gene_count[og] == 0)
    if zero_gene_ogs:
        print(f"WARNING: {len(zero_gene_ogs)} target orthogroup(s) had no "
              f"gene with InterProScan annotation found: {zero_gene_ogs}",
              file=sys.stderr)

    out_header = ["Orthogroup", "Sample", "Gene"]
    if evidence_cols is not None:
        out_header += evidence_cols

    with open(args.output, "w") as fh:
        fh.write("\t".join(out_header) + "\n")
        for row in out_rows:
            fh.write("\t".join(row) + "\n")

    print(f"\nDone. {len(out_rows)} (orthogroup, sample, gene) row(s) "
          f"-> {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
