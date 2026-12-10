#!/usr/bin/env python3
"""
Writes a cleaned copy of each sample's InterPro summary, dropping excluded
samples and genes on contigs flagged for removal.
    - Genes with no row in combined_coords.tsv are kept and counted separately.

Input:  list of *_interprosum.tsv paths, combined_coords.tsv,
        contigs_to_remove.tsv and excluded_samples.txt (contigs_to_remove.py)
Output: <sample>_interprosum.clean.tsv per kept sample in --output-dir;
        optional coverage TSV

Usage:
    python3 filter_clean_interpro.py \
        --interpro-tsv-list interprosum_tsv_paths.txt \
        --coords            combined_coords.tsv \
        --contigs-to-remove contigs_to_remove.tsv \
        --excluded-samples  excluded_samples.txt \
        --output-dir        clean_interpro/ \
        [--coverage-output  clean_interpro_coverage.tsv]


"""

import argparse
import csv
import os
import sys
from collections import defaultdict


def parse_args():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--interpro-tsv-list", required=True,
                        help="Text file with paths to {sample}_interprosum.tsv "
                             "files (one per line)")
    parser.add_argument("--coords", required=True,
                        help="Combined sample\\tgene_id\\tcontig\\tstart\\tend\\t"
                             "strand TSV (concatenation of extract_gtf_coords.py "
                             "and extract_metaeuk_gff_coords.py output)")
    parser.add_argument("--contigs-to-remove", required=True,
                        help="sample\\tcontig TSV from contigs_to_remove.py")
    parser.add_argument("--excluded-samples", required=True,
                        help="Text file of sample names to drop entirely, from "
                             "contigs_to_remove.py")
    parser.add_argument("--output-dir", required=True,
                        help="Directory to write {sample}_interprosum.clean.tsv "
                             "into (created if missing)")
    parser.add_argument("--coverage-output", default=None,
                        help="Optional TSV: one row per input sample, showing "
                             "total/kept/removed-by-contig/removed-by-exclusion/"
                             "no-coordinates gene counts")
    return parser.parse_args()


def main():
    args = parse_args()

    with open(args.excluded_samples) as f:
        excluded_samples = {l.strip() for l in f if l.strip()}

    contigs_to_remove = defaultdict(set)
    with open(args.contigs_to_remove) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            contigs_to_remove[row["sample"]].add(row["contig"])

    gene_contig = {}
    with open(args.coords) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            gene_contig[(row["sample"], row["gene_id"])] = row["contig"]
    print(f"Loaded {len(gene_contig)} gene coordinate(s) from {args.coords}",
          file=sys.stderr)

    with open(args.interpro_tsv_list) as f:
        tsv_paths = [l.strip() for l in f if l.strip()]

    os.makedirs(args.output_dir, exist_ok=True)

    coverage_rows = []

    for tsv_path in tsv_paths:
        if not os.path.exists(tsv_path):
            print(f"WARNING: {tsv_path} not found — skipping", file=sys.stderr)
            continue

        sample = os.path.basename(tsv_path).replace("_interprosum.tsv", "")

        if sample in excluded_samples:
            print(f"  {sample}: excluded entirely (>= pct-threshold contigs "
                  f"flagged)", file=sys.stderr)
            coverage_rows.append({
                "sample": sample, "total": 0, "kept": 0,
                "removed_flagged_contig": 0, "removed_excluded_sample": "all",
                "no_coordinates": 0,
            })
            continue

        removeset = contigs_to_remove.get(sample, set())
        out_path = os.path.join(args.output_dir, f"{sample}_interprosum.clean.tsv")

        n_total = n_kept = n_removed_contig = n_no_coords = 0
        with open(tsv_path) as fin, open(out_path, "w") as fout:
            reader = csv.DictReader(fin, delimiter="\t")
            fieldnames = reader.fieldnames or []
            if "Gene" not in fieldnames:
                print(f"WARNING: no 'Gene' column in {tsv_path} — skipping",
                      file=sys.stderr)
                continue
            writer = csv.DictWriter(fout, fieldnames=fieldnames, delimiter="\t")
            writer.writeheader()
            for row in reader:
                n_total += 1
                gene = row["Gene"].strip()
                contig = gene_contig.get((sample, gene))
                if contig is None:
                    n_no_coords += 1
                    writer.writerow(row)
                    n_kept += 1
                elif contig in removeset:
                    n_removed_contig += 1
                else:
                    writer.writerow(row)
                    n_kept += 1

        print(f"  {sample}: {n_kept}/{n_total} kept "
              f"({n_removed_contig} on flagged contigs, {n_no_coords} with no "
              f"coordinate lookup) -> {out_path}", file=sys.stderr)
        coverage_rows.append({
            "sample": sample, "total": n_total, "kept": n_kept,
            "removed_flagged_contig": n_removed_contig,
            "removed_excluded_sample": 0, "no_coordinates": n_no_coords,
        })

    if args.coverage_output:
        cols = ["sample", "total", "kept", "removed_flagged_contig",
                "removed_excluded_sample", "no_coordinates"]
        with open(args.coverage_output, "w") as fh:
            fh.write("\t".join(cols) + "\n")
            for row in coverage_rows:
                fh.write("\t".join(str(row[c]) for c in cols) + "\n")
        print(f"\nCoverage report -> {args.coverage_output}", file=sys.stderr)

    print(f"\nDone. {len(coverage_rows)} sample(s) processed -> {args.output_dir}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
