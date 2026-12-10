#!/usr/bin/env python3
"""
Merges per-lineage module_stats.py tables into one wide table so each
module's results can be compared across lineages.

Input:  per-lineage module_stats.py TSVs and one label per file
Output: one wide TSV, one row per (module_id, grouping_col), with module
        name/pathways, n_lineages_sig, then each lineage's stats prefixed
        "<label>_"

Usage:
    python3 merge_module_stats.py \
        --inputs Metamonada_module_stats.tsv Amoebozoa_module_stats.tsv \
        --labels Metamonada Amoebozoa \
        --output all_lineages_module_stats.tsv
"""


import argparse
import csv
import sys

SHARED = ["module_name", "pathway_ids", "pathway_names"]
KEY = ["module_id", "grouping_col"]


def parse_args():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--inputs", nargs="+", required=True)
    ap.add_argument("--labels", nargs="+", required=True)
    ap.add_argument("--output", required=True)
    return ap.parse_args()


def main():
    args = parse_args()
    if len(args.inputs) != len(args.labels):
        sys.exit("ERROR: --inputs and --labels must be the same length")

    tables, stat_cols, shared = {}, None, {}
    for path, label in zip(args.inputs, args.labels):
        with open(path) as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            cols = [c for c in (reader.fieldnames or []) if c not in KEY + SHARED]
            if stat_cols is None:
                stat_cols = cols
            tables[label] = {}
            for row in reader:
                key = (row["module_id"], row["grouping_col"])
                tables[label][key] = row
                shared.setdefault(key, {c: row.get(c, "NA") for c in SHARED})
    stat_cols = stat_cols or []

    out_cols = KEY + SHARED + ["n_lineages_sig"] + [
        f"{label}_{c}" for label in args.labels for c in stat_cols]
    rows = []
    for key in shared:
        out = dict(zip(KEY, key))
        out.update(shared[key])
        n_sig = 0
        for label in args.labels:
            row = tables[label].get(key)
            for c in stat_cols:
                out[f"{label}_{c}"] = row.get(c, "NA") if row else "NA"
            if row and row.get("significant_bh") == "yes":
                n_sig += 1
        out["n_lineages_sig"] = n_sig
        rows.append(out)

    rows.sort(key=lambda r: (-r["n_lineages_sig"], r["module_id"], r["grouping_col"]))
    with open(args.output, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=out_cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} module row(s) across {len(args.labels)} lineage(s) -> "
          f"{args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
