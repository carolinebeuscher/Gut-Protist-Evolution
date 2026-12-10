#!/usr/bin/env python3
"""
Picks candidate HA-specific HGT domains from alien_sum_stats.py results:
domains where some HA genes stand out from their neighbors and no FL genes do.

Keeps a domain when:
  - pct_HA_sig_vs_neighbors is a number > 0
      (some HA genes carrying it stand out from their genomic neighbors)
  - pct_FL_sig_vs_neighbors is 0 or NA
      (no FL gene carrying it stands out, or none were tested)
Then sorts by mean_HA (mean HA alien score), highest first. Rows with a
non-numeric mean_HA go last.

Input:  one or more *_domain_level.tsv files (alien_sum_stats.py)
Output: one TSV of the kept domains with a "group" column, sorted by mean_HA
        (highest first)

Usage:
    python3 filter_sig_alien_domains.py \
        --input  Metamonada_domain_level.tsv [Amoebozoa_domain_level.tsv ...] \
        --output sig_alien_domains.tsv

"""

import argparse
import csv
import sys


def parse_args():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", nargs="+", required=True,
                    help="One or more *_domain_level.tsv files")
    ap.add_argument("--output", required=True, help="Output TSV")
    return ap.parse_args()


def to_float(value):
    """float(value), or None for NA / blank / non-numeric."""
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def keep(row):
    pct_ha = to_float(row.get("pct_HA_sig_vs_neighbors"))
    pct_fl = to_float(row.get("pct_FL_sig_vs_neighbors"))
    ha_ok = pct_ha is not None and pct_ha > 0
    fl_ok = pct_fl is None or pct_fl == 0      # NA or 0
    return ha_ok and fl_ok


def main():
    args = parse_args()
    header, kept, n_total = None, [], 0

    for path in args.input:
        with open(path) as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            if header is None:
                header = reader.fieldnames
            elif reader.fieldnames != header:
                sys.exit(f"ERROR: {path} has different columns from {args.input[0]}")
            for row in reader:
                n_total += 1
                if keep(row):
                    kept.append(row)

    if header is None:
        sys.exit("ERROR: no input rows/headers read")

    # Highest mean HA alien score first; NA last
    kept.sort(key=lambda r: (to_float(r.get("mean_HA")) is None,
                             -(to_float(r.get("mean_HA")) or 0.0)))

    with open(args.output, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=header, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(kept)

    print(f"{len(kept)}/{n_total} domain row(s) kept -> {args.output}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
