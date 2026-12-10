#!/usr/bin/env python3
"""
Tests every KEGG module for a difference in how often it is functional
between groups. For each grouping column, with BH correction.
For each module x grouping column combination runs:
  - Fisher's exact test (odds ratio + p-value) if there's 2 groups
  - >Chi-squared test (statistic + p-value) of there's >2 groups

Input:  per-module functionality TSVs ({module}_functionality.tsv),
        pathway_module_ko.tsv (build_kegg_pathway_table.py)
Output: one TSV, one row per module x grouping column, with per-group counts,
        test statistic, p-value, BH p-value, significant_bh and the top
        missing KOs

Usage:
    python3 module_stats.py \
        --module-files M00001_functionality.tsv M00002_functionality.tsv ... \
        --pathway-module-ko pathway_module_ko.tsv \
        --output module_stats.tsv \
        [--grouping-cols host_association aerotolerance phylum] \
        [--subset-col clade_1 --subset-value Metamonada] \
        [--alpha 0.05] [--top-kos 5]

Only modules with at least 2 groups of >= 2 samples and some variation are
tested.
"""


import sys
import os
import argparse
import csv
from collections import defaultdict, Counter
from scipy.stats import fisher_exact, chi2_contingency


# Default grouping columns — any column present in the functionality TSV is valid
DEFAULT_GROUPING_COLS = [
    "host_association",
    "aerotolerance",
    "phylum",
    "class",
    "order",
    "family",
]


### Data loading ##

def load_functionality_tsv(path):
    """
    Read a {module}_functionality.tsv into a list of row dicts.
    Converts the 'functional' column to int (1=True, 0=False, None=unparseable).
    """
    rows = []
    with open(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            val = row.get("functional", "").strip()
            if val == "True":
                row["_functional"] = 1
            elif val == "False":
                row["_functional"] = 0
            else:
                row["_functional"] = None   # skip unparseable rows in tests
            rows.append(row)
    return rows


def load_pathway_info(pathway_module_ko):
    """
    Build {module_id: {"pathway_ids": [...], "pathway_names": [...],
                        "module_name": str}} from pathway_module_ko.tsv.
    """
    info = defaultdict(lambda: {"pathway_ids": [], "pathway_names": [],
                                "module_name": "NA"})
    with open(pathway_module_ko) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            mid  = row.get("module_id", "").strip()
            if not mid or mid == "NA":
                continue
            pid  = row.get("pathway_id",   "NA").strip()
            pnm  = row.get("pathway_name", "NA").strip()
            mnm  = row.get("module_name",  "NA").strip()
            if pid not in info[mid]["pathway_ids"]:
                info[mid]["pathway_ids"].append(pid)
            if pnm not in info[mid]["pathway_names"]:
                info[mid]["pathway_names"].append(pnm)
            info[mid]["module_name"] = mnm
    return info


### Statistical tests ###

def bh_correct(pvals):
    """Benjamini-Hochberg FDR correction, input order preserved."""
    n = len(pvals)
    order = sorted(range(n), key=lambda i: pvals[i])
    adjusted = [1.0] * n
    running_min = 1.0
    for rank in range(n - 1, -1, -1):
        i = order[rank]
        running_min = min(running_min, pvals[i] * n / (rank + 1))
        adjusted[i] = min(running_min, 1.0)
    return adjusted


def fisher_test(group_a, group_b):
    """
    Fisher's exact test on a 2x2 table:
        [[a_true, a_false], [b_true, b_false]]
    Returns (odds_ratio, p_value).
    """
    a_true  = sum(group_a)
    a_false = len(group_a) - a_true
    b_true  = sum(group_b)
    b_false = len(group_b) - b_true

    table = [[a_true, a_false],
             [b_true, b_false]]
    odds_ratio, p_value = fisher_exact(table, alternative="two-sided")
    return odds_ratio, p_value


def chi2_test(groups):
    """
    Chi-squared test across >2 groups.
    groups: {group_label: [0/1, ...]}
    Returns (chi2_stat, p_value), or (None, None) if the contingency table is
    degenerate — e.g. every group is 100% functional or 0% functional, so an
    entire column (true_count or false_count) sums to zero across all groups.
    chi2_contingency can't compute expected frequencies in that case (they'd
    all be zero), and there's no variation to test anyway.
    """
    # Build contingency table: rows = groups, cols = [true_count, false_count]
    table = []
    for vals in groups.values():
        true_count  = sum(vals)
        false_count = len(vals) - true_count
        table.append([true_count, false_count])

    col_totals = [sum(col) for col in zip(*table)]
    if any(total == 0 for total in col_totals):
        return None, None

    chi2, p, dof, expected = chi2_contingency(table)
    return chi2, p


### Missing KO analysis ###

def top_missing_kos(rows, group_col, group_label, n_top):
    """
    For samples in the specified group, count how often each KO appears
    in the missing_kos column. Returns the top n_top as a comma-separated string.
    """
    ko_counter = Counter()
    for row in rows:
        if row.get(group_col, "").strip() != group_label:
            continue
        missing = row.get("missing_kos", "").strip()
        if missing and missing != "NA":
            for ko in missing.split():
                if ko.startswith("K") and ko[1:].isdigit():
                    ko_counter[ko] += 1

    if not ko_counter:
        return "NA"
    top = [ko for ko, _ in ko_counter.most_common(n_top)]
    return ",".join(top)


### Core analysis per module ###

def analyse_module(rows, grouping_cols, alpha, n_top):
    """
    For each grouping column, test whether functional rates differ across groups.
    Returns a list of result dicts (one per significant grouping column).
    """
    results = []

    for col in grouping_cols:
        # Check the column exists in this TSV
        if rows and col not in rows[0]:
            continue

        # Group rows by the value of this column; skip NA/empty
        groups = defaultdict(list)
        for row in rows:
            label = row.get(col, "").strip()
            func  = row["_functional"]
            if label and label != "NA" and func is not None:
                groups[label].append(func)

        # Need at least 2 groups each with >=2 samples to run a test
        valid_groups = {k: v for k, v in groups.items() if len(v) >= 2}
        if len(valid_groups) < 2:
            continue

        group_labels = sorted(valid_groups.keys())

        # Choose test based on number of groups
        if len(valid_groups) == 2:
            a_label, b_label = group_labels
            stat, p = fisher_test(valid_groups[a_label], valid_groups[b_label])
            stat_name      = "odds_ratio"
            groups_compared = "{} vs {}".format(a_label, b_label)
        else:
            stat, p = chi2_test(valid_groups)
            stat_name      = "chi2"
            groups_compared = ",".join(group_labels)

        if p is None:
            # Degenerate table — no variation to test (e.g. every group is
            # 100% or 0% functional)
            continue

        # Identify the more dysfunctional group (lowest proportion of functional=True)
        rates = {label: sum(vals) / len(vals)
                 for label, vals in valid_groups.items()}
        dysfunctional_group = min(rates, key=rates.get)

        # Most common missing KOs in the dysfunctional group
        missing_kos = top_missing_kos(rows, col, dysfunctional_group, n_top)

        results.append({
            "grouping_col":       col,
            "groups_compared":    groups_compared,
            "group_n":            ";".join(f"{l}={len(valid_groups[l])}" for l in group_labels),
            "group_pct_functional": ";".join(
                f"{l}={round(100 * rates[l], 1)}" for l in group_labels),
            "stat_name":          stat_name,
            "stat_value":         round(stat, 6),
            "p_value":            p,
            "dysfunctional_group": dysfunctional_group,
            "sig_KOs":            missing_kos,
        })

    return results


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)

    parser.add_argument("--module-files",       nargs="+", required=True,
                        help="{module}_functionality.tsv files")
    parser.add_argument("--pathway-module-ko",  required=True,
                        help="pathway_module_ko.tsv from build_kegg_pathway_table.py")
    parser.add_argument("--output",             required=True,
                        help="Output TSV path")
    parser.add_argument("--alpha",              type=float, default=0.05,
                        help="Significance cutoff (default: 0.05)")
    parser.add_argument("--top-kos",            type=int,   default=5,
                        help="Number of top missing KOs to report (default: 5)")
    parser.add_argument("--grouping-cols",      nargs="+",
                        default=DEFAULT_GROUPING_COLS,
                        help="Columns to test (default: {})".format(
                             " ".join(DEFAULT_GROUPING_COLS)))
    parser.add_argument("--subset-col",         default=None,
                        help="Column to restrict samples by (e.g. clade_1)")
    parser.add_argument("--subset-value",       default=None,
                        help="Keep only samples whose --subset-col equals this "
                             "(case-insensitive, e.g. Metamonada)")
    args = parser.parse_args()
    if bool(args.subset_col) != bool(args.subset_value):
        parser.error("--subset-col and --subset-value go together")

    print("Loading pathway info...", file=sys.stderr)
    pathway_info = load_pathway_info(args.pathway_module_ko)

    out_cols = [
        "module_id", "module_name", "pathway_ids", "pathway_names",
        "grouping_col", "groups_compared", "group_n", "group_pct_functional",
        "stat_name", "stat_value", "p_value", "p_value_bh", "significant_bh",
        "dysfunctional_group", "sig_KOs",
    ]

    all_rows = []
    for module_file in sorted(args.module_files):
        # Derive module_id from filename: M00001_functionality.tsv -> M00001
        module_id = os.path.basename(module_file).replace("_functionality.tsv", "")

        rows = load_functionality_tsv(module_file)
        if args.subset_col:
            want = args.subset_value.strip().lower()
            rows = [r for r in rows
                    if r.get(args.subset_col, "").strip().lower() == want]
        if not rows:
            continue

        info        = pathway_info.get(module_id, {})
        for res in analyse_module(rows, args.grouping_cols, args.alpha, args.top_kos):
            res.update({
                "module_id":     module_id,
                "module_name":   info.get("module_name", "NA"),
                "pathway_ids":   ",".join(info.get("pathway_ids",   ["NA"])),
                "pathway_names": ",".join(info.get("pathway_names", ["NA"])),
            })
            all_rows.append(res)

    # BH across modules, separately for each grouping column
    by_col = defaultdict(list)
    for r in all_rows:
        by_col[r["grouping_col"]].append(r)
    for rows_col in by_col.values():
        for r, padj in zip(rows_col, bh_correct([r["p_value"] for r in rows_col])):
            r["p_value_bh"]     = round(padj, 6)
            r["significant_bh"] = "yes" if padj < args.alpha else "no"
            r["p_value"]        = round(r["p_value"], 6)

    all_rows.sort(key=lambda r: (r["grouping_col"], r["p_value_bh"]))
    with open(args.output, "w") as fh:
        fh.write("\t".join(out_cols) + "\n")
        for r in all_rows:
            fh.write("\t".join(str(r[c]) for c in out_cols) + "\n")

    where = (f" ({args.subset_col} == {args.subset_value})" if args.subset_col else "")
    n_sig = sum(r["significant_bh"] == "yes" for r in all_rows)
    print(f"Done{where}. {len(all_rows)} module x column row(s), {n_sig} "
          f"significant (BH < {args.alpha}) -> {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
