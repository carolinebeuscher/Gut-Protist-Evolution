#!/usr/bin/env python3
"""
Builds the summary tables for the HGT figures from the curated per-lineage
HGT inventory tables and alien_sum_stats.py results: domains per functional
category, and pairwise overlap of candidate domains between lineages.

Input:  per lineage, an inventory TSV and its *_domain_level.tsv (--lineage
        NAME=inventory.tsv,domain_level.tsv); theme-to-category map
Output: in --outdir: table_domains.tsv, table_category_summary.tsv,
        table_overlap.tsv, table_shared_domains.tsv

Usage:
    python3 hgt_tables_summary.py \
        --lineage Stramenopiles=01_inventory_stramenopiles_L1.tsv,str_domain_level.tsv \
        --lineage Amoebozoans=02_inventory_amoebozoa_L2.tsv,amoeb_domain_level.tsv \
        --theme-map hgt_table_theme_map.tsv \
        --outdir HGT_RESULTS/tables \
        [--min-mean-ha 0.2] [--inventory-only-overlap Apicomplexa] \
        [--overlap-table 05_overlap_counts.tsv]

Overlap lists are domains with mean_HA >= --min-mean-ha and
pct_HA_sig_vs_neighbors > 0 (or inventory IDs for --inventory-only-overlap
lineages); pairs are tested with a hypergeometric test, BH corrected.
table_category_summary.tsv feeds plot_hgt_category_matrix.R and
table_overlap.tsv feeds plot_hgt_overlap.R.
"""

import sys
import os
import re
import csv
import argparse
import itertools
from collections import defaultdict
from scipy.stats import hypergeom

csv.field_size_limit(sys.maxsize)

IPR_RE = re.compile(r"IPR\d{6}")
# ID cells that only give a count ("IPR001189 + 4 others", "five entries")
UNLISTED_RE = re.compile(r"\+\s*\d+|\bentries\b", re.IGNORECASE)


### Data loading ###

def load_inventory(path):
    """Return [(theme, protein, [ids], unlisted)] for rows with a Theme."""
    rows = []
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            theme = (row.get("Theme") or "").strip()
            if not theme:
                continue
            ids_cell = row.get("InterPro IDs") or ""
            rows.append((theme, (row.get("Protein / domain") or "").strip(),
                         IPR_RE.findall(ids_cell), bool(UNLISTED_RE.search(ids_cell))))
    return rows


def load_theme_map(path):
    """Return {(lineage, theme): (category, [extra domain ids])}."""
    themes = {}
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            extra = [d.strip() for d in (row.get("extra_domain_ids") or "").split(",") if d.strip()]
            themes[(row["lineage"].strip(), row["theme"].strip())] = (row["category"].strip(), extra)
    return themes


def load_domain_level(path):
    """Return {domain_id: row} for every domain in the file."""
    with open(path) as fh:
        return {row["domain_id"]: row for row in csv.DictReader(fh, delimiter="\t")}


def to_float(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def is_candidate(row, min_mean_ha):
    """mean_HA >= min_mean_ha and pct_HA_sig_vs_neighbors > 0 (not NA)."""
    mean_ha, pct = to_float(row.get("mean_HA")), to_float(row.get("pct_HA_sig_vs_neighbors"))
    return mean_ha is not None and pct is not None and mean_ha >= min_mean_ha and pct > 0


def load_overlap_table(path):
    """Return {frozenset of L-numbers: shared count} from 05_overlap_counts.tsv."""
    expected = {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            labels = re.findall(r"L(\d+)", row.get("Comparison", ""))
            if "∩" in row.get("Comparison", "") and labels:
                expected[frozenset(int(n) for n in labels)] = int(row["Shared IDs"])
    return expected


### Statistics ###

def bh_correct(pvals):
    """Benjamini-Hochberg FDR correction (same procedure as pathways_summary_stats.py)."""
    n = len(pvals)
    order = sorted(range(n), key=lambda i: pvals[i])
    adjusted = [1.0] * n
    running_min = 1.0
    for rank in range(n - 1, -1, -1):
        i = order[rank]
        running_min = min(running_min, pvals[i] * n / (rank + 1))
        adjusted[i] = min(running_min, 1.0)
    return adjusted


### Main ###

def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--lineage", action="append", required=True,
                        help="NAME=inventory.tsv,domain_level.tsv (repeat per lineage; "
                             "order sets L1, L2, ... and the plot order)")
    parser.add_argument("--theme-map", required=True,
                        help="TSV: lineage, theme, category, extra_domain_ids")
    parser.add_argument("--outdir", required=True, help="Output directory")
    parser.add_argument("--min-mean-ha", type=float, default=0.2,
                        help="Minimum mean HA alien score for the overlap lists (default: 0.2)")
    parser.add_argument("--inventory-only-overlap", nargs="*", default=[],
                        help="Lineages whose overlap list is their inventory IDs only")
    parser.add_argument("--overlap-table", default=None,
                        help="05_overlap_counts.tsv, to check the computed overlaps against (optional)")
    args = parser.parse_args()

    lineages, inventory, domain_level = [], {}, {}
    for spec in args.lineage:
        try:
            name, paths = spec.split("=", 1)
            inv_path, dom_path = paths.split(",")
        except ValueError:
            sys.exit(f"ERROR: --lineage expects NAME=inventory.tsv,domain_level.tsv, got '{spec}'")
        lineages.append(name)
        inventory[name] = load_inventory(inv_path)
        domain_level[name] = load_domain_level(dom_path)

    theme_map = load_theme_map(args.theme_map)
    missing = sorted({(L, t) for L in lineages for t, _, _, _ in inventory[L]} - set(theme_map))
    if missing:
        sys.exit("ERROR: themes missing from --theme-map:\n  "
                 + "\n  ".join(f"{L} | {t}" for L, t in missing))

    # (lineage, category) -> {domain_id: theme}
    by_cat = defaultdict(dict)
    for L in lineages:
        for theme, protein, ids, unlisted in inventory[L]:
            cat, extra = theme_map[(L, theme)]
            if unlisted and not extra:
                print(f"  WARNING: {L} | {theme} | '{protein}' lists IDs only as a count and "
                      f"the theme map has no extra_domain_ids for it", file=sys.stderr)
            for d in ids:
                by_cat[(L, cat)].setdefault(d, theme)
        for (L2, theme), (cat, extra) in theme_map.items():
            if L2 == L:
                for d in extra:
                    by_cat[(L, cat)].setdefault(d, theme)

    inv_ids = {L: set() for L in lineages}
    for (L, _), doms in by_cat.items():
        inv_ids[L].update(doms)

    os.makedirs(args.outdir, exist_ok=True)

    # table_domains.tsv
    dom_rows, failing = [], []
    for (L, cat), doms in by_cat.items():
        for d, theme in doms.items():
            row = domain_level[L].get(d, {})
            if not row or not is_candidate(row, args.min_mean_ha):
                failing.append(f"{L}:{d}")
            dom_rows.append({
                "lineage": L, "category": cat, "theme": theme, "domain_id": d,
                "domain_name": row.get("domain_name", "NA"), "n_HA": row.get("n_HA", "NA"),
                "mean_HA": row.get("mean_HA", "NA"),
                "pct_HA_sig_vs_neighbors": row.get("pct_HA_sig_vs_neighbors", "NA"),
            })
    if failing:
        print(f"  WARNING: {len(failing)} inventory domains fail mean_HA >= {args.min_mean_ha} and "
              f"pct_HA_sig_vs_neighbors > 0 (or are missing): {', '.join(sorted(set(failing)))}",
              file=sys.stderr)
    dom_rows.sort(key=lambda r: (lineages.index(r["lineage"]), r["category"], r["domain_id"]))
    write_tsv(os.path.join(args.outdir, "table_domains.tsv"), dom_rows,
              ["lineage", "category", "theme", "domain_id", "domain_name",
               "n_HA", "mean_HA", "pct_HA_sig_vs_neighbors"])

    # table_category_summary.tsv
    summary_rows = []
    for L in lineages:
        for cat in sorted({c for (L2, c) in by_cat if L2 == L}):
            doms = by_cat[(L, cat)]
            scores = [s for s in (to_float(domain_level[L].get(d, {}).get("mean_HA")) for d in doms)
                      if s is not None]
            summary_rows.append({
                "lineage": L, "category": cat, "n_domains": len(doms),
                "n_lineage_domains": len(inv_ids[L]),
                "mean_alien_score": round(sum(scores) / len(scores), 3) if scores else "NA",
                "themes": "; ".join(sorted(set(doms.values()))),
            })
    write_tsv(os.path.join(args.outdir, "table_category_summary.tsv"), summary_rows,
              ["lineage", "category", "n_domains", "n_lineage_domains", "mean_alien_score", "themes"])

    # table_overlap.tsv
    lists = {}
    for L in lineages:
        if L in args.inventory_only_overlap:
            lists[L] = inv_ids[L]
        else:
            lists[L] = {d for d, row in domain_level[L].items() if is_candidate(row, args.min_mean_ha)}
    overlap_rows = []
    for a, b in itertools.combinations(lineages, 2):
        universe = set(domain_level[a]) & set(domain_level[b])
        A, B = lists[a] & universe, lists[b] & universe
        shared = A & B
        k = len(shared)
        expected = len(A) * len(B) / len(universe) if universe else 0
        p = hypergeom.sf(k - 1, len(universe), len(A), len(B)) if k else 1.0
        overlap_rows.append({
            "lineage_a": a, "lineage_b": b, "universe": len(universe),
            "n_a": len(A), "n_b": len(B), "shared_domains": k,
            "expected_domains": round(expected, 2),
            "enrichment": round(k / expected, 2) if expected else "NA",
            "p_value": p, "shared_ids": ",".join(sorted(shared)),
        })
    for r, padj in zip(overlap_rows, bh_correct([r["p_value"] for r in overlap_rows])):
        r["p_bh"] = padj
    write_tsv(os.path.join(args.outdir, "table_overlap.tsv"), overlap_rows,
              ["lineage_a", "lineage_b", "universe", "n_a", "n_b", "shared_domains",
               "expected_domains", "enrichment", "p_value", "p_bh", "shared_ids"])

    # table_shared_domains.tsv
    owners = defaultdict(list)
    for L in lineages:
        for d in lists[L]:
            owners[d].append(L)
    shared_rows = []
    for d, Ls in owners.items():
        if len(Ls) < 2:
            continue
        name = next((domain_level[L][d]["domain_name"] for L in Ls if d in domain_level[L]), "NA")
        shared_rows.append({
            "domain_id": d, "domain_name": name, "n_lineages": len(Ls), "lineages": ",".join(Ls),
            "in_inventories": ",".join(L for L in Ls if d in inv_ids[L]),
            "mean_HA": "; ".join(f"{L}: {domain_level[L][d]['mean_HA']}" for L in Ls),
        })
    shared_rows.sort(key=lambda r: (-r["n_lineages"], r["lineages"], r["domain_name"]))
    write_tsv(os.path.join(args.outdir, "table_shared_domains.tsv"), shared_rows,
              ["domain_id", "domain_name", "n_lineages", "lineages", "in_inventories", "mean_HA"])

    # report, and check against 05_overlap_counts.tsv
    for L in lineages:
        src = "inventory" if L in args.inventory_only_overlap else "domain_level filter"
        print(f"  {L}: {len(inv_ids[L])} inventory domains; overlap list {len(lists[L])} ({src})",
              file=sys.stderr)
    if args.overlap_table:
        check = load_overlap_table(args.overlap_table)
        for combo, want in sorted(check.items(), key=lambda x: sorted(x[0])):
            names = [lineages[n - 1] for n in sorted(combo) if n <= len(lineages)]
            if len(names) != len(combo):
                continue
            got = len(set.intersection(*(lists[L] for L in names)))
            flag = "ok" if got == want else "DIFFERS"
            print(f"  check {' ∩ '.join(f'L{n}' for n in sorted(combo))}: table {want}, "
                  f"computed {got} [{flag}]", file=sys.stderr)
    for r in overlap_rows:
        print(f"  {r['lineage_a']} x {r['lineage_b']}: {r['shared_domains']} shared, "
              f"expected {r['expected_domains']}, BH p = {r['p_bh']:.2g}", file=sys.stderr)
    print(f"Done. Written to {args.outdir}", file=sys.stderr)


def write_tsv(path, rows, cols):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
