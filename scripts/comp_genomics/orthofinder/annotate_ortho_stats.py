#!/usr/bin/env python3
"""
Adds domain_ids and domain_names columns to an orthogroup_stats.py table,
listing every InterPro domain found on the genes of each orthogroup.

Input:  orthogroup_stats.py output TSV, pull_all_annots.py output TSV
Output: the stats TSV with two columns added at the end (semicolon-joined,
        sorted by IPR ID; NA if no domains)

Usage:
    python3 annotate_ortho_stats.py \
        --orthogroup-stats orthogroups_host_association.tsv \
        --domain-hits      annots_in_orthogroups.tsv \
        --output           orthogroups_host_association_with_domains.tsv
"""

import argparse
import csv
import re
import sys
from collections import defaultdict


def parse_args():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--orthogroup-stats", required=True,
                        help="An orthogroup_stats.py output TSV (any "
                             "grouping column's file)")
    parser.add_argument("--domain-hits", required=True,
                        help="pull_domain_annots_for_orthogroups.py's output TSV "
                             "(needs an 'Orthogroup' column and an 'Interpro' column)")
    parser.add_argument("--output", required=True,
                        help="Output TSV path")
    return parser.parse_args()


def parse_interpro_field(interpro_str):
    """
    Parses a raw Interpro column value, e.g. "IPR012345-Some kinase domain,
    IPR099999-Another domain (2)" into [(ipr_id, domain_name), ...].
    Same convention as interpro_summary.py's parse_interpro_field(), minus
    the occurrence count (not needed here).
    """
    interpro_str = interpro_str.strip()
    if not interpro_str or interpro_str == "-":
        return []
    pairs = []
    for entry in re.split(r',(?=IPR\d+)', interpro_str):
        entry = entry.strip()
        if not entry:
            continue
        entry = re.sub(r'\s*\(\d+\)\s*$', '', entry)  # drop trailing "(N)" count
        parts = entry.split("-", 1)
        if len(parts) != 2:
            continue
        ipr_id, domain_name = parts[0].strip(), parts[1].strip()
        if re.match(r'^IPR\d+$', ipr_id):
            pairs.append((ipr_id, domain_name))
    return pairs


def load_domains_by_orthogroup(domain_hits_path):
    """Returns {orthogroup: sorted [(domain_id, domain_name), ...]} (deduped),
    parsed from every gene's Interpro column in domain_hits_path."""
    domains = defaultdict(set)
    with open(domain_hits_path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        rows = list(reader)
        required = {"Orthogroup", "Interpro"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            if not rows:
                # no genes pulled (e.g. no target orthogroups) — nothing to add
                return {}
            sys.exit(f"ERROR: {domain_hits_path} is missing column(s): "
                     f"{sorted(missing)}")
        for row in rows:
            og = row["Orthogroup"].strip()
            if not og:
                continue
            for ipr_id, domain_name in parse_interpro_field(row.get("Interpro", "")):
                domains[og].add((ipr_id, domain_name))
    return {og: sorted(pairs) for og, pairs in domains.items()}


def main():
    args = parse_args()

    print(f"Loading domain hits from {args.domain_hits}...", file=sys.stderr)
    domains_by_og = load_domains_by_orthogroup(args.domain_hits)
    print(f"  {len(domains_by_og)} orthogroup(s) with at least one domain hit",
          file=sys.stderr)

    print(f"Loading orthogroup stats from {args.orthogroup_stats}...", file=sys.stderr)
    with open(args.orthogroup_stats) as f:
        reader = csv.DictReader(f, delimiter="\t")
        in_cols = reader.fieldnames or []
        if "orthogroup" not in in_cols:
            sys.exit(f"ERROR: {args.orthogroup_stats} has no 'orthogroup' "
                     f"column.\n  Available columns: {in_cols}")
        rows = list(reader)
    print(f"  {len(rows)} orthogroup row(s)", file=sys.stderr)

    out_cols = in_cols + ["domain_ids", "domain_names"]
    n_matched = 0

    with open(args.output, "w") as fh:
        fh.write("\t".join(out_cols) + "\n")
        for row in rows:
            og = row["orthogroup"].strip()
            pairs = domains_by_og.get(og, [])
            if pairs:
                n_matched += 1
                row["domain_ids"]   = ";".join(d for d, _ in pairs)
                row["domain_names"] = ";".join(n or "NA" for _, n in pairs)
            else:
                row["domain_ids"]   = "NA"
                row["domain_names"] = "NA"
            fh.write("\t".join(row.get(c, "NA") for c in out_cols) + "\n")

    print(f"\nDone. {n_matched}/{len(rows)} orthogroup row(s) matched at "
          f"least one domain hit -> {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
