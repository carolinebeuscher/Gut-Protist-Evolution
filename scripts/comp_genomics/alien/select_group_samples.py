#!/usr/bin/env python3
"""
From a list of per-sample files, keeps only those whose sample belongs to the
chosen group(s) in grouping_key.tsv.

Input:  grouping_key.tsv, group filters (VALUE:COLUMN), per-sample file paths
        and the file-name suffix to strip
Output: text file of the kept paths and text file of the kept sample names

Usage:
    python3 select_group_samples.py \
        --grouping-key   grouping_key.tsv \
        --groups         Ciliates:taxonomic_group \
        --suffix         _alien.tsv \
        --paths          out/Accas/Accas_alien.tsv out/Tetth/Tetth_alien.tsv ... \
        --output-paths   group_alien_paths.txt \
        --output-samples group_samples.txt
"""

import argparse
import csv
import os
import sys


def parse_args():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--grouping-key", required=True)
    ap.add_argument("--groups", nargs="+", required=True, help="VALUE:COLUMN entries")
    ap.add_argument("--suffix", required=True)
    ap.add_argument("--paths", nargs="*", default=[])
    ap.add_argument("--output-paths", required=True)
    ap.add_argument("--output-samples", required=True)
    return ap.parse_args()


def taxonomic_group(row):
    """Same priority chain as alien_sum_stats.py / orthogroup_stats.py."""
    # "or" handles short rows, where csv.DictReader fills missing columns with None
    phylum = (row.get("phylum") or "").strip()
    clade_1 = (row.get("clade_1") or "").strip()
    clade_2 = (row.get("clade_2") or "").strip()
    if phylum == "Apicomplexa":
        return "Apicomplexa"
    if clade_1 == "Amoebozoa":
        return "Amoebozoa"
    if clade_1 == "Metamonada":
        return "Metamonada"
    if phylum == "Ciliophora":
        return "Ciliates"
    if clade_2 == "Stramenopiles":
        return "Stramenopiles"
    return "Other"


def main():
    args = parse_args()
    wanted = []
    for entry in args.groups:
        if ":" not in entry:
            sys.exit(f"ERROR: --groups entry '{entry}' must be VALUE:COLUMN")
        value, col = entry.rsplit(":", 1)
        wanted.append((value.strip().lower(), col.strip()))

    members = set()
    with open(args.grouping_key) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        cols = set(reader.fieldnames or [])
        for _, col in wanted:
            if col != "taxonomic_group" and col not in cols:
                sys.exit(f"ERROR: column '{col}' not in {args.grouping_key}")
        for row in reader:
            sample = (row.get("sample_id") or "").strip()
            for value, col in wanted:
                label = taxonomic_group(row) if col == "taxonomic_group" else (row.get(col) or "")
                if label.strip().lower() == value:
                    members.add(sample)
                    break

    kept = []
    for path in args.paths:
        base = os.path.basename(path)
        sample = base[:-len(args.suffix)] if base.endswith(args.suffix) else base
        if sample in members:
            kept.append((sample, path))

    with open(args.output_paths, "w") as fh:
        fh.writelines(p + "\n" for _, p in kept)
    with open(args.output_samples, "w") as fh:
        fh.writelines(s + "\n" for s, _ in kept)

    print(f"{len(kept)}/{len(args.paths)} sample(s) in {', '.join(args.groups)}: "
          f"{[s for s, _ in kept]}", file=sys.stderr)
    if not kept:
        print("WARNING: no samples in the chosen group(s) — downstream contig QC "
              "outputs will be empty", file=sys.stderr)


if __name__ == "__main__":
    main()
