#!/usr/bin/env python3
"""
Picks target orthogroups from an orthogroup_stats.py table: BH-significant and
with log2fc passing a filter (default HA-enriched, log2fc > 0).

Input:  orthogroup_stats.py output TSV
Output: text file of orthogroup IDs (one per line) and a TSV of the matching
        rows

Usage:
    python3 select_target_orthogroups.py \
        --input         Metamonada_orthogroups.tsv \
        --log2fc-filter ">0" \
        --output-ids    Metamonada_target_orthogroups.txt \
        --output-tsv    Metamonada_target_orthogroups.tsv
"""

import argparse
import csv
import operator
import re
import sys

OPS = {">": operator.gt, ">=": operator.ge, "<": operator.lt, "<=": operator.le}


def parse_args():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", required=True, help="orthogroup_stats.py output TSV")
    ap.add_argument("--log2fc-filter", default=">0",
                    help='">0", "<0", ">=1", "<=-1", ... or "any" (default: ">0")')
    ap.add_argument("--output-ids", required=True)
    ap.add_argument("--output-tsv", required=True)
    return ap.parse_args()


def parse_filter(text):
    """Returns a function float -> bool, or None for no filter."""
    text = str(text).strip()
    if text.lower() in ("", "any", "none", "both"):
        return None
    m = re.fullmatch(r"(>=|<=|>|<)\s*(-?\d+(?:\.\d+)?)", text)
    if not m:
        sys.exit(f'ERROR: --log2fc-filter "{text}" not understood; use e.g. '
                 f'">0", "<0", ">=1" or "any"')
    op, cutoff = OPS[m.group(1)], float(m.group(2))
    return lambda x: op(x, cutoff)


def main():
    args = parse_args()
    test = parse_filter(args.log2fc_filter)

    with open(args.input) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        header = reader.fieldnames or []
        rows = list(reader)

    if test is not None and rows and "log2fc" not in header:
        sys.exit(f"ERROR: {args.input} has no log2fc column (comparison has more "
                 f"than 2 labels?) — use --log2fc-filter any")

    kept = []
    for row in rows:
        if row.get("significant_bh") != "yes":
            continue
        if test is not None:
            try:
                if not test(float(row["log2fc"])):
                    continue
            except (TypeError, ValueError):
                continue
        kept.append(row)

    with open(args.output_ids, "w") as fh:
        for row in kept:
            fh.write(row["orthogroup"] + "\n")
    with open(args.output_tsv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=header, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(kept)

    print(f"{len(kept)}/{len(rows)} orthogroup(s) significant with log2fc "
          f"{args.log2fc_filter} -> {args.output_ids}", file=sys.stderr)


if __name__ == "__main__":
    main()
