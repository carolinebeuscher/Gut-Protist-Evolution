#!/usr/bin/env python3
"""
Merges per-lineage orthogroup_stats.py tables into one wide table.

Input:  per-lineage orthogroup_stats.py TSVs and one label per file
Output: one wide TSV, one row per orthogroup, with n_lineages_sig,
        n_lineages_target, then each lineage's stats prefixed "<label>_"

Incldues two summary columns:
    n_lineages_sig      lineages with significant_bh == yes
    n_lineages_target   lineages with significant_bh == yes AND log2fc
                        passing --log2fc-filter
Rows are sorted by n_lineages_target, then n_lineages_sig (descending)

Usage:
    python3 merge_orthogroup_stats.py \
        --inputs  Metamonada_orthogroups.tsv Amoebozoa_orthogroups.tsv \
        --labels  Metamonada Amoebozoa \
        [--log2fc-filter ">0"] \
        --output  all_lineages_orthogroups.tsv
"""

import argparse
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from select_target_orthogroups import parse_filter   # noqa: E402


def parse_args():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--inputs", nargs="+", required=True)
    ap.add_argument("--labels", nargs="+", required=True,
                    help="One lineage label per input, same order")
    ap.add_argument("--log2fc-filter", default=">0")
    ap.add_argument("--output", required=True)
    return ap.parse_args()


def main():
    args = parse_args()
    if len(args.inputs) != len(args.labels):
        sys.exit("ERROR: --inputs and --labels must be the same length")
    test = parse_filter(args.log2fc_filter)

    tables, cols_by_label = {}, {}
    for path, label in zip(args.inputs, args.labels):
        with open(path) as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            cols_by_label[label] = [c for c in (reader.fieldnames or []) if c != "orthogroup"]
            tables[label] = {}
            for row in reader:
                tables[label][row["orthogroup"]] = row
    all_ogs = sorted({og for t in tables.values() for og in t})

    out_cols = ["orthogroup", "n_lineages_sig", "n_lineages_target"]
    for label in args.labels:
        out_cols += [f"{label}_{c}" for c in cols_by_label[label]]

    rows = []
    for og in all_ogs:
        out = {"orthogroup": og}
        n_sig = n_target = 0
        for label in args.labels:
            row = tables[label].get(og)
            for c in cols_by_label[label]:
                out[f"{label}_{c}"] = row.get(c, "NA") if row else "NA"
            if row and row.get("significant_bh") == "yes":
                n_sig += 1
                if test is None:
                    n_target += 1
                else:
                    try:
                        if test(float(row.get("log2fc"))):
                            n_target += 1
                    except (TypeError, ValueError):
                        pass
        out["n_lineages_sig"], out["n_lineages_target"] = n_sig, n_target
        rows.append(out)

    rows.sort(key=lambda r: (-r["n_lineages_target"], -r["n_lineages_sig"], r["orthogroup"]))
    with open(args.output, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=out_cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    print(f"{len(rows)} orthogroup(s) across {len(args.labels)} lineage(s) -> "
          f"{args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
