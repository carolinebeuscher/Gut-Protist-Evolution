#!/usr/bin/env python3
"""
Writes a cleaned copy of each sample's alien table, dropping excluded samples
and genes on contigs flagged for removal. Genes with no contig are kept.

Input:  list of *_alien.tsv paths, combined_coords.tsv,
        contigs_to_remove.tsv and excluded_samples.txt (contigs_to_remove.py)
Output: <sample>_alien.clean.tsv per kept sample in --output-dir; optional
        coverage TSV

Usage:
    python3 filter_clean_alien.py \
        --alien-tsv-list    alien_tsv_paths.txt \
        --coords            combined_coords.tsv \
        --contigs-to-remove contigs_to_remove.tsv \
        --excluded-samples  excluded_samples.txt \
        --output-dir        clean_alien/ \
        [--coverage-output  clean_alien_coverage.tsv]


"""

import argparse
import csv
import os
import sys
from collections import defaultdict


def parse_args():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--alien-tsv-list", required=True,
                        help="Text file with paths to {sample}_alien.tsv files "
                             "(one per line)")
    parser.add_argument("--coords", required=True,
                        help="combined_coords.tsv (sample\\tgene_id\\tcontig\\t...)")
    parser.add_argument("--contigs-to-remove", required=True,
                        help="sample\\tcontig TSV from contigs_to_remove.py")
    parser.add_argument("--excluded-samples", required=True,
                        help="Text file of sample names to drop entirely, from "
                             "contigs_to_remove.py")
    parser.add_argument("--output-dir", required=True,
                        help="Directory to write {sample}_alien.clean.tsv into "
                             "(created if missing)")
    parser.add_argument("--coverage-output", default=None,
                        help="Optional TSV: one row per input sample with "
                             "total/kept/removed/no-coordinates gene counts")
    parser.add_argument("--delimiter", default="|",
                        help="Gene ID delimiter for the fallback contig lookup "
                             "(default '|', same as contig_alien_qc.py)")
    parser.add_argument("--contig-field", type=int, default=2,
                        help="1-indexed field of the gene ID holding the contig, "
                             "for the fallback lookup (default 2, same as "
                             "contig_alien_qc.py)")
    return parser.parse_args()


def main():
    args = parse_args()

    with open(args.excluded_samples) as f:
        excluded_samples = {l.strip() for l in f if l.strip()}

    contigs_to_remove = defaultdict(set)
    with open(args.contigs_to_remove) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            contigs_to_remove[row["sample"]].add(row["contig"])

    gene_contig = {}
    with open(args.coords) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            gene_contig[(row["sample"], row["gene_id"])] = row["contig"]
    print(f"Loaded {len(gene_contig)} gene coordinate(s) from {args.coords}",
          file=sys.stderr)

    with open(args.alien_tsv_list) as f:
        tsv_paths = [l.strip() for l in f if l.strip()]

    os.makedirs(args.output_dir, exist_ok=True)
    coverage_rows = []

    for tsv_path in tsv_paths:
        if not os.path.exists(tsv_path):
            print(f"WARNING: {tsv_path} not found — skipping", file=sys.stderr)
            continue

        sample = os.path.basename(tsv_path).replace("_alien.tsv", "")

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
        out_path = os.path.join(args.output_dir, f"{sample}_alien.clean.tsv")

        n_total = n_kept = n_removed = n_no_coords = 0
        with open(tsv_path) as fin:
            reader = csv.DictReader(fin, delimiter="\t")
            fieldnames = reader.fieldnames or []
            if "query" not in fieldnames:
                print(f"WARNING: no 'query' column in {tsv_path} — skipping",
                      file=sys.stderr)
                continue
            with open(out_path, "w", newline="") as fout:
                writer = csv.DictWriter(fout, fieldnames=fieldnames, delimiter="\t",
                                        lineterminator="\n")
                writer.writeheader()
                for row in reader:
                    n_total += 1
                    gene = (row.get("query") or "").strip()
                    contig = gene_contig.get((sample, gene))
                    if contig is None:
                        fields = gene.split(args.delimiter)
                        if len(fields) >= args.contig_field:
                            contig = fields[args.contig_field - 1]
                    if contig is None:
                        n_no_coords += 1
                    elif contig in removeset:
                        n_removed += 1
                        continue
                    writer.writerow(row)
                    n_kept += 1

        print(f"  {sample}: {n_kept}/{n_total} kept ({n_removed} on flagged "
              f"contigs, {n_no_coords} with no contig lookup) -> {out_path}",
              file=sys.stderr)
        coverage_rows.append({
            "sample": sample, "total": n_total, "kept": n_kept,
            "removed_flagged_contig": n_removed,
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
