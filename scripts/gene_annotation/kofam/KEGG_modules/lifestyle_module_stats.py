#!/usr/bin/env python3
"""
Separates oxygen-driven from gut-driven KEGG module losses by comparing how
often each module is functional in FL aerobic, FL anaerobic and HA anaerobic
species (Fisher's exact tests, BH corrected).

Input:  directory (or list) of {module}_functionality.tsv files; optional
        pathway_module_ko.tsv, grouping_key.tsv and relabel file
Output: in --outdir, prefixed by --prefix: _all_modules.tsv, _summary.tsv,
        _o2_driven.tsv, _gut_specific.tsv, _gut_gains.tsv

Usage:
    python3 lifestyle_module_stats.py \
        --module-dir module_results \
        --outdir lifestyle_stats \
        [--pathway-module-ko pathway_module_ko.tsv] \
        [--grouping-key grouping_key.tsv] [--relabel label_fixes.tsv] \
        [--prefix no_ciliates] [--exclude phylum=Ciliophora] [--only ...] \
        [--alpha 0.05] [--top-kos 5]

Three tests per module: 
    - HA vs FL
    - aerobic vs anaerobic
    -  FL anaerobic vs HA anaerobic (the gut effect with oxygen held constant)
"""

import sys
import os
import glob
import argparse
import csv
from collections import Counter
from scipy.stats import fisher_exact


GROUPS = {
    "FL":      lambda h, a: h == "FL",
    "HA":      lambda h, a: h == "HA",
    "aer":     lambda h, a: a == "aerobic",
    "anaer":   lambda h, a: a == "anaerobic",
    "FLaer":   lambda h, a: h == "FL" and a == "aerobic",
    "FLanaer": lambda h, a: h == "FL" and a == "anaerobic",
    "HAanaer": lambda h, a: h == "HA" and a == "anaerobic",
}

# (test name, group A, group B)
TESTS = [
    ("HAvsFL",             "HA",      "FL"),
    ("aero",               "aer",     "anaer"),
    ("FLanaer_vs_HAanaer", "FLanaer", "HAanaer"),
]


### Data loading ###

def load_labels(path):
    """Read {sample_id: (host_association, aerotolerance)} from a TSV."""
    labels = {}
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            labels[row["sample_id"].strip()] = (row["host_association"].strip(),
                                                row["aerotolerance"].strip())
    return labels


def load_module_names(pathway_module_ko):
    """Build {module_id: module_name} from pathway_module_ko.tsv."""
    names = {}
    if not pathway_module_ko:
        return names
    with open(pathway_module_ko) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            mid = row.get("module_id", "").strip()
            if mid and mid != "NA":
                names[mid] = row.get("module_name", "NA").strip()
    return names


def parse_pairs(pairs, flag):
    """Turn ['phylum=Ciliophora', ...] into [('phylum', 'Ciliophora'), ...]."""
    parsed = []
    for p in pairs:
        if "=" not in p:
            sys.exit(f"ERROR: {flag} expects COLUMN=VALUE, got '{p}'")
        col, val = p.split("=", 1)
        parsed.append((col.strip(), val.strip()))
    return parsed


def keep_sample(row, exclude, only):
    if any(row.get(c, "").strip() == v for c, v in exclude):
        return False
    if only and not any(row.get(c, "").strip() == v for c, v in only):
        return False
    return True


def load_functionality_tsv(path, gk_labels, relabel, exclude, only):
    """
    Read a {module}_functionality.tsv and return a list of
    (sample_id, host_association, aerotolerance, functional, missing_kos)
    for retained samples with a parseable functional value.
    """
    rows = []
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            val = row.get("functional", "").strip()
            if val not in ("True", "False"):
                continue
            if not keep_sample(row, exclude, only):
                continue
            sid = row["sample_id"].strip()
            ha, ae = row.get("host_association", "").strip(), row.get("aerotolerance", "").strip()
            if sid in gk_labels:
                ha, ae = gk_labels[sid]
            if sid in relabel:
                ha, ae = relabel[sid]
            rows.append((sid, ha, ae, 1 if val == "True" else 0,
                         row.get("missing_kos", "").split()))
    return rows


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


def analyse_module(rows, n_top):
    """Return % functional and n per group, a raw p per test, and top missing KOs in HA anaerobes."""
    res = {}
    counts = {}
    for g, fn in GROUPS.items():
        vals = [f for _, h, a, f, _ in rows if fn(h, a)]
        counts[g] = (sum(vals), len(vals))
        res[f"{g}_pct_functional"] = round(100 * sum(vals) / len(vals), 1) if vals else "NA"
        res[f"{g}_n"] = len(vals)

    for name, a, b in TESTS:
        (a_true, a_n), (b_true, b_n) = counts[a], counts[b]
        if a_n == 0 or b_n == 0:
            res[f"{name}_p"] = 1.0
            continue
        _, p = fisher_exact([[a_true, a_n - a_true], [b_true, b_n - b_true]],
                            alternative="two-sided")
        res[f"{name}_p"] = p

    missing = Counter(ko for _, h, a, _, kos in rows
                      if GROUPS["HAanaer"](h, a) for ko in kos)
    res["top_missing_KOs_HAanaer"] = ",".join(f"{ko}({c})" for ko, c in missing.most_common(n_top))
    return res


### Output ###

def write_tsv(path, rows, cols):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--module-dir",        default=None,
                        help="Directory of {module}_functionality.tsv files")
    parser.add_argument("--module-files",      nargs="+", default=None,
                        help="Specific {module}_functionality.tsv files to use "
                             "instead of everything in --module-dir")
    parser.add_argument("--pathway-module-ko", default=None,
                        help="pathway_module_ko.tsv, used for module names (optional)")
    parser.add_argument("--grouping-key",      default=None,
                        help="Take host_association/aerotolerance from this grouping key "
                             "instead of the functionality TSVs (optional)")
    parser.add_argument("--relabel",           default=None,
                        help="TSV (sample_id, host_association, aerotolerance) of label "
                             "overrides, applied last (optional)")
    parser.add_argument("--exclude",           nargs="*", default=[],
                        help="COLUMN=VALUE pairs; drop matching samples (e.g. phylum=Ciliophora)")
    parser.add_argument("--only",              nargs="*", default=[],
                        help="COLUMN=VALUE pairs; keep only matching samples (e.g. clade_1=Metamonada)")
    parser.add_argument("--outdir",            required=True,
                        help="Output directory")
    parser.add_argument("--prefix",            default="lifestyle",
                        help="Output file prefix (default: lifestyle)")
    parser.add_argument("--alpha",             type=float, default=0.05,
                        help="Significance cutoff (default: 0.05)")
    parser.add_argument("--top-kos",           type=int, default=5,
                        help="Number of most-missing KOs in HA anaerobes to report (default: 5)")
    args = parser.parse_args()

    exclude = parse_pairs(args.exclude, "--exclude")
    only    = parse_pairs(args.only, "--only")
    gk_labels = load_labels(args.grouping_key) if args.grouping_key else {}
    relabel   = load_labels(args.relabel) if args.relabel else {}
    names     = load_module_names(args.pathway_module_ko)

    if bool(args.module_dir) == bool(args.module_files):
        parser.error("give exactly one of --module-dir or --module-files")
    files = (sorted(args.module_files) if args.module_files else
             sorted(glob.glob(os.path.join(args.module_dir, "*_functionality.tsv"))))
    if not files:
        sys.exit(f"ERROR: no *_functionality.tsv files given/found")
    print(f"Loading {len(files)} module files...", file=sys.stderr)
    if exclude:
        print(f"  excluding: {exclude}", file=sys.stderr)
    if only:
        print(f"  only: {only}", file=sys.stderr)

    results = []
    for path in files:
        rows = load_functionality_tsv(path, gk_labels, relabel, exclude, only)
        if not rows:
            continue
        mid = os.path.basename(path).split("_")[0]
        res = {"module_id": mid, "module_name": names.get(mid, "NA")}
        res.update(analyse_module(rows, args.top_kos))
        results.append(res)

    if not results:
        sys.exit("ERROR: no samples left after filtering")

    for name, _, _ in TESTS:
        adj = bh_correct([r[f"{name}_p"] for r in results])
        for r, p in zip(results, adj):
            r[f"{name}_p_bh"] = p

    sizes = {g: results[0][f"{g}_n"] for g in GROUPS}
    print(f"  group sizes (first module): {sizes}", file=sys.stderr)
    if sizes["FLanaer"] < 3 or sizes["HAanaer"] < 3:
        print("  WARNING: FL anaerobic or HA anaerobic group has <3 samples; "
              "FLanaer_vs_HAanaer test has little power", file=sys.stderr)

    os.makedirs(args.outdir, exist_ok=True)
    out = lambda name: os.path.join(args.outdir, f"{args.prefix}_{name}.tsv")
    cols = (["module_id", "module_name"]
            + [f"{g}_pct_functional" for g in ("FLaer", "FLanaer", "HAanaer", "FL", "HA", "aer", "anaer")]
            + [f"{g}_n" for g in ("FLaer", "FLanaer", "HAanaer", "FL", "HA", "aer", "anaer")]
            + [f"{t}_{s}" for t, _, _ in TESTS for s in ("p", "p_bh")]
            + ["top_missing_KOs_HAanaer"])
    a = args.alpha
    pct = lambda r, g: r[f"{g}_pct_functional"] if r[f"{g}_pct_functional"] != "NA" else 0

    write_tsv(out("all_modules"),
              sorted(results, key=lambda r: r["FLanaer_vs_HAanaer_p"]), cols)

    o2 = [r for r in results if r["aero_p_bh"] < a and r["FLanaer_vs_HAanaer_p"] >= a]
    write_tsv(out("o2_driven"), sorted(o2, key=lambda r: r["aero_p_bh"]), cols)

    gut = [r for r in results
           if r["FLanaer_vs_HAanaer_p_bh"] < a and pct(r, "HAanaer") < pct(r, "FLanaer")]
    write_tsv(out("gut_specific"), sorted(gut, key=lambda r: r["FLanaer_vs_HAanaer_p_bh"]), cols)

    gains = [r for r in results
             if r["FLanaer_vs_HAanaer_p"] < a and pct(r, "HAanaer") > pct(r, "FLanaer")]
    write_tsv(out("gut_gains"), sorted(gains, key=lambda r: r["FLanaer_vs_HAanaer_p"]), cols)

    summary = [{"test": t,
                "n_modules": len(results),
                "sig_raw": sum(r[f"{t}_p"] < a for r in results),
                "sig_bh":  sum(r[f"{t}_p_bh"] < a for r in results)} for t, _, _ in TESTS]
    write_tsv(out("summary"), summary, ["test", "n_modules", "sig_raw", "sig_bh"])

    for s in summary:
        print(f"  {s['test']}: {s['sig_raw']} raw / {s['sig_bh']} BH significant "
              f"of {s['n_modules']}", file=sys.stderr)
    print(f"Done. O2-driven: {len(o2)}, gut-specific: {len(gut)}, gut gains: {len(gains)}. "
          f"Written to {args.outdir}", file=sys.stderr)


if __name__ == "__main__":
    main()
