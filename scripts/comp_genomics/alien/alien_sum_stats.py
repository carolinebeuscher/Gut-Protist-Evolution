#!/usr/bin/env python3
"""
For one taxonomic group and a list of target InterPro domains, tests whether
genes carrying each domain have higher alien scores in HA than FL species,
AND whether individual genes stand out from their genomic neighbors (a sign
of HGT). Run once per group. 

Input:  target domain list, list of *_interprosum.tsv paths,
        combined_coords.tsv, list of *_alien.tsv paths, grouping_key.tsv,
        group name
Output: {prefix}_domain_level.tsv, {prefix}_gene_level.tsv and
        {prefix}_domain_coverage.tsv

    - Domain level: Welch's t-test + Mann-Whitney U on all
        domain-carrying genes, BH corrected, log2fc = log2((mean_HA + 1) /
        (mean_FL + 1)). 
    - Gene level: genes above --alien-threshold are compared with
        their neighbors (robust Crawford-Howell test, BH corrected).


Usage:
    python3 alien_sum_stats.py \
        --domains-file      significant_domains.txt \
        --interpro-tsv-list clean_interprosum_tsv_paths.txt \
        --coords            combined_coords.tsv \
        --alien-files       alien_tsv_paths.txt \
        --grouping-key      grouping_key.tsv \
        --group             Stramenopiles \
        --output-prefix     stramenopiles \
        [--n-neighbors 3] [--min-flanking-genes 2] [--min-neighbor-scores 3] \
        [--alien-threshold 0.2] [--alpha 0.05]


"""

import argparse
import csv
import math
import os
import re
import statistics
import sys
from collections import defaultdict

from scipy.stats import t as t_dist
from scipy.stats import ttest_ind, mannwhitneyu


MAD_SCALE = 1.4826  # makes MAD a consistent estimator of SD under normality
GROUP_ORDER = ["Ciliates", "Apicomplexa", "Stramenopiles", "Amoebozoa",
               "Metamonada", "Eukaryota", "Other"]


def parse_args():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--domains-file", required=True,
                        help="Target IPR domain list — bare IPR IDs one per "
                             "line, or the 3-column IPR_ID<TAB>entry_Type"
                             "<TAB>domain_name convention")
    parser.add_argument("--interpro-tsv-list", required=True,
                        help="Text file with paths to (ideally clean/filtered) "
                             "{sample}_interprosum.tsv files, one per line")
    parser.add_argument("--coords", required=True,
                        help="Combined sample\\tgene_id\\tcontig\\tstart\\tend\\t"
                             "strand TSV")
    parser.add_argument("--alien-files", required=True,
                        help="Text file with paths to {sample}_alien.tsv or "
                             "_alien_ipr.tsv files, one per line")
    parser.add_argument("--grouping-key", required=True,
                        help="grouping_key.tsv (sample_id, phylum, clade_1, "
                             "clade_2, host_association, ...)")
    parser.add_argument("--group", required=True, choices=GROUP_ORDER,
                        help="Restrict to this one taxonomic group per run "
                             f"(one of: {', '.join(GROUP_ORDER)}). "
                             "'Eukaryota' is a special value that bypasses "
                             "the taxonomic restriction entirely and "
                             "includes every sample — use it for domains "
                             "you expect to be universal/not lineage-"
                             "specific, since every sample is some kind of "
                             "Eukaryota and restricting to any one of the "
                             "other six groups would otherwise exclude "
                             "everyone else")
    parser.add_argument("--n-neighbors", type=int, default=3,
                        help="Number of upstream/downstream neighbors (default: 3)")
    parser.add_argument("--min-flanking-genes", type=int, default=2,
                        help="Minimum genes required both upstream and "
                             "downstream for a target gene to be tested "
                             "(default: 2)")
    parser.add_argument("--min-neighbor-scores", type=int, default=3,
                        help="Minimum usable neighbor scores required to run "
                             "the per-gene Crawford-Howell test (default: 3)")
    parser.add_argument("--alien-threshold", type=float, default=0.2,
                        help="Gates ONLY the per-gene neighbor-context test, "
                             "not the HA-vs-FL comparison (default: 0.2, the "
                             "threshold used throughout this pipeline for "
                             "what counts as elevated). A gene is only "
                             "tested against its neighbors if its OWN "
                             "alien_score is above this value — asking "
                             "'is this gene elevated vs its neighbors' only "
                             "makes sense for a gene that could itself be "
                             "alien. Genes at or below it still appear in "
                             "both output files and still count toward the "
                             "HA-vs-FL alien_score comparison, which always "
                             "uses every gene regardless of this threshold")
    parser.add_argument("--alpha", type=float, default=0.05,
                        help="Significance threshold applied to FDR-adjusted "
                             "p-values (default: 0.05)")
    parser.add_argument("--output-prefix", required=True,
                        help="Output prefix; produces {prefix}_gene_level.tsv "
                             "and {prefix}_domain_level.tsv")
    return parser.parse_args()


def sample_name_from_path(path, suffixes):
    base = os.path.basename(path)
    for suffix in suffixes:
        if base.endswith(suffix):
            return base[: -len(suffix)]
    return base


def load_target_domains(domains_file):
    """Returns {ipr_id: domain_name}. domain_name is "" if not given."""
    domains = {}
    with open(domains_file) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split("\t")
            ipr_id = parts[0].strip()
            name = parts[2].strip() if len(parts) > 2 else ""
            domains[ipr_id] = name
    return domains


def load_sample_groups_and_ha(grouping_key_path):
    """Returns ({sample_id: group_name}, {sample_id: host_association})."""
    groups = {}
    host_assoc = {}
    with open(grouping_key_path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            sample = row["sample_id"].strip()
            phylum = row.get("phylum", "").strip()
            clade_1 = row.get("clade_1", "").strip()
            clade_2 = row.get("clade_2", "").strip()
            domain = row.get("domain", "").strip()

            if phylum == "Apicomplexa":
                group = "Apicomplexa"
            elif clade_1 == "Amoebozoa":
                group = "Amoebozoa"
            elif clade_1 == "Metamonada":
                group = "Metamonada"
            elif phylum == "Ciliophora":
                group = "Ciliates"
            elif clade_2 == "Stramenopiles":
                group = "Stramenopiles"
            else:
                group = "Other"
            groups[sample] = group
            host_assoc[sample] = row.get("host_association", "").strip()
    return groups, host_assoc


def parse_interpro_field(interpro_str):
    """Mirrors extract_domain_genes.py's parse_interpro_field()."""
    interpro_str = interpro_str.strip()
    if not interpro_str or interpro_str == "-":
        return []
    ids = []
    for entry in re.split(r',(?=IPR\d+)', interpro_str):
        entry = entry.strip()
        if not entry:
            continue
        entry = re.sub(r'\s*\(\d+\)\s*$', '', entry)
        ipr_id = entry.split("-", 1)[0].strip()
        if re.match(r'^IPR\d+$', ipr_id):
            ids.append(ipr_id)
    return ids


def load_coords(coords_path):
    gene_coord = {}
    by_contig = defaultdict(list)
    with open(coords_path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            sample, gene_id = row["sample"], row["gene_id"]
            contig, start, end, strand = (
                row["contig"], int(row["start"]), int(row["end"]), row["strand"])
            gene_coord[(sample, gene_id)] = (contig, start, end, strand)
            by_contig[(sample, contig)].append((start, gene_id))

    contig_genes = {}
    for key, genes in by_contig.items():
        genes.sort(key=lambda g: g[0])
        contig_genes[key] = genes

    return gene_coord, contig_genes


def load_alien_scores(alien_files_list):
    scores = {}
    with open(alien_files_list) as f:
        alien_paths = [l.strip() for l in f if l.strip()]
    for alien_path in alien_paths:
        if not os.path.exists(alien_path):
            print(f"WARNING: {alien_path} not found — skipping", file=sys.stderr)
            continue
        sample = sample_name_from_path(alien_path, ("_alien_ipr.tsv", "_alien.tsv"))
        with open(alien_path) as f:
            reader = csv.DictReader(f, delimiter="\t")
            for row in reader:
                gene = row.get("query", "").strip()
                score_str = row.get("alien_score", "").strip()
                if not gene or not score_str:
                    continue
                try:
                    scores[(sample, gene)] = float(score_str)
                except ValueError:
                    continue
    return scores


def find_target_genes(interpro_tsv_list, target_domains):
    with open(interpro_tsv_list) as f:
        tsv_paths = [l.strip() for l in f if l.strip()]

    hits = []
    for tsv_path in tsv_paths:
        if not os.path.exists(tsv_path):
            print(f"WARNING: {tsv_path} not found — skipping", file=sys.stderr)
            continue
        sample = sample_name_from_path(
            tsv_path, ("_interprosum.clean.tsv", "_interprosum.tsv"))
        with open(tsv_path) as f:
            reader = csv.DictReader(f, delimiter="\t")
            if "Interpro" not in (reader.fieldnames or []):
                print(f"WARNING: no 'Interpro' column in {tsv_path} — skipping",
                      file=sys.stderr)
                continue
            for row in reader:
                ipr_ids = parse_interpro_field(row.get("Interpro", ""))
                matched = target_domains.intersection(ipr_ids)
                for domain_id in matched:
                    hits.append((sample, row["Gene"].strip(), domain_id))
    return hits


def robust_crawford_howell(target_score, neighbor_scores, min_neighbor_scores):
    """
    Returns (t_statistic, df, p_value, note). note is "" on success, else
    "insufficient_neighbor_scores" / "zero_variance_among_neighbors".
    """
    n = len(neighbor_scores)
    if n < min_neighbor_scores:
        return None, None, None, "insufficient_neighbor_scores"

    median = statistics.median(neighbor_scores)
    mad = statistics.median([abs(x - median) for x in neighbor_scores])
    scaled_mad = mad * MAD_SCALE
    if scaled_mad == 0:
        return None, None, None, "zero_variance_among_neighbors"

    df = n - 1
    t_stat = (target_score - median) / (scaled_mad * math.sqrt((n + 1) / n))
    p_value = 2 * (1 - t_dist.cdf(abs(t_stat), df))
    return t_stat, df, p_value, ""


def benjamini_hochberg(p_values):
    """Returns BH-adjusted p-values, same order/length as p_values (floats only)."""
    m = len(p_values)
    if m == 0:
        return []
    order = sorted(range(m), key=lambda i: p_values[i])
    adjusted = [0.0] * m
    prev_min = 1.0
    for rank in range(m, 0, -1):
        idx = order[rank - 1]
        q = p_values[idx] * m / rank
        prev_min = min(prev_min, q)
        adjusted[idx] = prev_min
    return adjusted


def summary_stats(vals):
    if not vals:
        return 0, None, None, None, None
    return (len(vals), statistics.mean(vals), statistics.median(vals),
            min(vals), max(vals))


def main():
    args = parse_args()

    print(f"Loading target domains from {args.domains_file}...", file=sys.stderr)
    target_domains = load_target_domains(args.domains_file)
    print(f"  {len(target_domains)} domain(s) loaded", file=sys.stderr)

    print(f"Loading sample groups/host-association from {args.grouping_key}...",
          file=sys.stderr)
    sample_groups, sample_ha = load_sample_groups_and_ha(args.grouping_key)

    print(f"Loading coordinates from {args.coords}...", file=sys.stderr)
    gene_coord, contig_genes = load_coords(args.coords)
    print(f"  {len(gene_coord)} gene coordinate(s), "
          f"{len(contig_genes)} (sample, contig) group(s)", file=sys.stderr)

    print(f"Loading alien scores from {args.alien_files}...", file=sys.stderr)
    alien_scores = load_alien_scores(args.alien_files)
    print(f"  {len(alien_scores)} gene alien score(s) loaded", file=sys.stderr)

    print(f"Scanning for genes carrying {sorted(target_domains)}...", file=sys.stderr)
    target_hits = find_target_genes(args.interpro_tsv_list, set(target_domains))
    print(f"  {len(target_hits)} (gene, domain) hit(s) found", file=sys.stderr)

    n_wrong_group = 0
    n_bad_ha = 0
    n_no_coords = 0
    n_edge_skipped = 0
    n_no_score = 0
    n_below_threshold = 0
    gene_rows = []
    pvalue_idx = []
    pvalues = []

    # Per-domain breakdown of exactly why each hit did/didn't make it into
    # gene_rows — so a domain missing from the final output can be traced to
    # a specific cause instead of just "probably the alien threshold".
    domain_total_hits = defaultdict(int)
    domain_diag = defaultdict(lambda: defaultdict(int))
    for _, _, d in target_hits:
        domain_total_hits[d] += 1

    for sample, gene_id, domain_id in target_hits:
        # --group Eukaryota bypasses the taxonomic restriction entirely
        # (every sample in grouping_key.tsv is Eukaryota) — it can't be
        # implemented as just another value inside sample_groups, since
        # that's a mutually-exclusive per-sample classification and a
        # sample can only ever get ONE of those labels.
        if args.group != "Eukaryota" and sample_groups.get(sample) != args.group:
            n_wrong_group += 1
            domain_diag[domain_id]["wrong_group"] += 1
            continue
        ha = sample_ha.get(sample)
        if ha not in ("HA", "FL"):
            n_bad_ha += 1
            domain_diag[domain_id]["bad_ha"] += 1
            continue

        coord = gene_coord.get((sample, gene_id))
        if coord is None:
            n_no_coords += 1
            domain_diag[domain_id]["no_coords"] += 1
            continue
        contig, start, end, strand = coord
        ordered = contig_genes.get((sample, contig), [])
        idx = next((i for i, (s, g) in enumerate(ordered) if g == gene_id), None)
        if idx is None:
            n_no_coords += 1
            domain_diag[domain_id]["no_coords"] += 1
            continue

        n_upstream_avail = idx
        n_downstream_avail = len(ordered) - idx - 1
        if (n_upstream_avail < args.min_flanking_genes
                or n_downstream_avail < args.min_flanking_genes):
            n_edge_skipped += 1
            domain_diag[domain_id]["edge_skipped"] += 1
            continue

        target_score = alien_scores.get((sample, gene_id))
        if target_score is None:
            n_no_score += 1
            domain_diag[domain_id]["no_score"] += 1
            continue
        domain_diag[domain_id]["included"] += 1

        n = args.n_neighbors
        upstream = ordered[max(0, idx - n):idx][::-1]
        downstream = ordered[idx + 1:idx + 1 + n]
        neighbor_scores = []
        for _, ngene in upstream + downstream:
            score = alien_scores.get((sample, ngene))
            if score is not None:
                neighbor_scores.append(score)

        # --alien-threshold gates ONLY the neighbor-context test, not the
        # HA-vs-FL comparison below — that comparison uses every gene's own
        # alien_score regardless of value. The neighbor test only makes
        # sense asking "is this gene elevated vs its neighbors" for a gene
        # that could itself be considered alien in the first place.
        if target_score > args.alien_threshold:
            t_stat, df, p_value, note = robust_crawford_howell(
                target_score, neighbor_scores, args.min_neighbor_scores)
        else:
            n_below_threshold += 1
            domain_diag[domain_id]["below_threshold_not_tested_vs_neighbors"] += 1
            t_stat, df, p_value, note = None, None, None, (
                f"alien_score <= {args.alien_threshold} — not tested vs "
                f"neighbors (still included in the HA-vs-FL comparison)")
        neighbor_median = statistics.median(neighbor_scores) if neighbor_scores else None

        row = {
            "sample": sample, "host_association": ha, "domain_id": domain_id,
            "domain_name": target_domains.get(domain_id, ""),
            "gene_id": gene_id, "contig": contig,
            "n_genes_on_contig": len(ordered),
            "target_alien_score": target_score,
            "n_neighbor_scores": len(neighbor_scores),
            "neighbor_median_alien_score": (
                round(neighbor_median, 4) if neighbor_median is not None else "NA"),
            "raw_difference": (
                round(target_score - neighbor_median, 4)
                if neighbor_median is not None else "NA"),
            "t_statistic": round(t_stat, 4) if t_stat is not None else "NA",
            "df": df if df is not None else "NA",
            "p_value": p_value,
            "note": note,
        }
        if p_value is not None:
            pvalue_idx.append(len(gene_rows))
            pvalues.append(p_value)
        gene_rows.append(row)

    adjusted = benjamini_hochberg(pvalues)
    pfdr_by_idx = {i: p for i, p in zip(pvalue_idx, adjusted)}
    for i, row in enumerate(gene_rows):
        if i in pfdr_by_idx:
            row["p_value_fdr"] = pfdr_by_idx[i]
            row["significant_vs_neighbors"] = (
                "yes" if pfdr_by_idx[i] < args.alpha else "no")
        else:
            row["p_value_fdr"] = "NA"
            row["significant_vs_neighbors"] = "NA"
        row["p_value"] = round(row["p_value"], 6) if row["p_value"] is not None else "NA"
        row["p_value_fdr"] = (round(row["p_value_fdr"], 6)
                              if row["p_value_fdr"] != "NA" else "NA")

    if n_wrong_group:
        print(f"{n_wrong_group} hit(s) belonged to a different group than "
              f"--group {args.group} — excluded", file=sys.stderr)
    if n_bad_ha:
        print(f"WARNING: {n_bad_ha} hit(s) had a host_association value "
              f"other than 'HA'/'FL' — excluded", file=sys.stderr)
    if n_no_coords:
        print(f"WARNING: {n_no_coords} hit(s) had no coordinate entry — "
              f"skipped", file=sys.stderr)
    if n_edge_skipped:
        print(f"WARNING: {n_edge_skipped} hit(s) had fewer than "
              f"{args.min_flanking_genes} flanking genes — skipped", file=sys.stderr)
    if n_no_score:
        print(f"WARNING: {n_no_score} hit(s) had no alien_score of their "
              f"own — skipped", file=sys.stderr)
    if n_below_threshold:
        print(f"{n_below_threshold} hit(s) had alien_score <= "
              f"{args.alien_threshold} — not tested against neighbors, but "
              f"still included in the HA-vs-FL comparison", file=sys.stderr)

    gene_cols = ["sample", "host_association", "domain_id", "domain_name",
                 "gene_id", "contig", "n_genes_on_contig", "target_alien_score",
                 "n_neighbor_scores", "neighbor_median_alien_score",
                 "raw_difference", "t_statistic", "df", "p_value",
                 "p_value_fdr", "significant_vs_neighbors", "note"]

    def gene_sort_key(r):
        if r["p_value_fdr"] != "NA":
            return (0, r["p_value_fdr"])
        rd = r["raw_difference"]
        return (1, -abs(rd) if rd != "NA" else float("inf"))

    gene_rows.sort(key=gene_sort_key)
    gene_out = f"{args.output_prefix}_gene_level.tsv"
    with open(gene_out, "w") as fh:
        fh.write("\t".join(gene_cols) + "\n")
        for row in gene_rows:
            fh.write("\t".join(str(row[c]) for c in gene_cols) + "\n")
    print(f"\n{len(gene_rows)} gene(s) -> {gene_out}", file=sys.stderr)

    # ---- domain-level HA vs FL comparison -------------------------------
    by_domain_ha = defaultdict(lambda: defaultdict(list))   # domain -> HA/FL -> [scores]
    by_domain_neighbor_sig = defaultdict(
        lambda: defaultdict(lambda: {"tested": 0, "sig": 0}))  # domain -> HA/FL -> counts
    for row in gene_rows:
        by_domain_ha[row["domain_id"]][row["host_association"]].append(
            row["target_alien_score"])
        if row["significant_vs_neighbors"] != "NA":
            bucket = by_domain_neighbor_sig[row["domain_id"]][row["host_association"]]
            bucket["tested"] += 1
            if row["significant_vs_neighbors"] == "yes":
                bucket["sig"] += 1

    domain_results = []
    for domain_id in target_domains:
        ha_vals = by_domain_ha[domain_id].get("HA", [])
        fl_vals = by_domain_ha[domain_id].get("FL", [])
        if not ha_vals and not fl_vals:
            continue

        n_ha, mean_ha, median_ha, min_ha, max_ha = summary_stats(ha_vals)
        n_fl, mean_fl, median_fl, min_fl, max_fl = summary_stats(fl_vals)
        all_identical = len(set(ha_vals + fl_vals)) == 1

        if n_ha >= 2 and n_fl >= 2 and not all_identical:
            t_stat, t_p = ttest_ind(ha_vals, fl_vals, equal_var=False)
            t_stat, t_p, t_note = round(float(t_stat), 4), round(float(t_p), 6), ""
        elif all_identical:
            t_stat, t_p, t_note = None, None, "all values identical"
        else:
            t_stat, t_p, t_note = None, None, (
                f"insufficient data (n_HA={n_ha}, n_FL={n_fl}; need >=2 per group)")

        if n_ha >= 1 and n_fl >= 1 and not all_identical:
            try:
                mw_stat, mw_p = mannwhitneyu(ha_vals, fl_vals, alternative="two-sided")
                mw_stat, mw_p, mw_note = round(float(mw_stat), 4), round(float(mw_p), 6), ""
            except ValueError as e:
                mw_stat, mw_p, mw_note = None, None, str(e)
        elif all_identical:
            mw_stat, mw_p, mw_note = None, None, "all values identical"
        else:
            mw_stat, mw_p, mw_note = None, None, (
                f"insufficient data (n_HA={n_ha}, n_FL={n_fl})")

        # alien_score's mathematical floor is -1 (a gene with a perfect
        # in-group hit and zero out-group hit: 0/max - max/max = -1), so the
        # "+1" pseudocount — which only protects against alien_score == 0 —
        # can still divide by exactly zero if mean_HA or mean_FL lands on
        # -1.0. Treated as its own degenerate case (NA + note) rather than
        # crashing, same as the other edge cases above.
        if mean_ha is None or mean_fl is None:
            log2fc, log2fc_note = "NA", ""
        elif mean_ha <= -1 or mean_fl <= -1:
            log2fc, log2fc_note = "NA", (
                f"undefined: mean_HA+1={mean_ha + 1:.4g} and/or "
                f"mean_FL+1={mean_fl + 1:.4g} is <= 0")
        else:
            log2fc = round(math.log2((mean_ha + 1) / (mean_fl + 1)), 4)
            log2fc_note = ""

        ha_nb = by_domain_neighbor_sig[domain_id].get("HA", {"tested": 0, "sig": 0})
        fl_nb = by_domain_neighbor_sig[domain_id].get("FL", {"tested": 0, "sig": 0})
        pct_ha_nb = (round(100 * ha_nb["sig"] / ha_nb["tested"], 1)
                    if ha_nb["tested"] else "NA")
        pct_fl_nb = (round(100 * fl_nb["sig"] / fl_nb["tested"], 1)
                    if fl_nb["tested"] else "NA")

        domain_results.append({
            "domain_id": domain_id, "domain_name": target_domains.get(domain_id, ""),
            "group": args.group,
            "n_HA": n_ha, "n_FL": n_fl,
            "mean_HA": round(mean_ha, 4) if mean_ha is not None else "NA",
            "mean_FL": round(mean_fl, 4) if mean_fl is not None else "NA",
            "median_HA": round(median_ha, 4) if median_ha is not None else "NA",
            "median_FL": round(median_fl, 4) if median_fl is not None else "NA",
            "min_HA": round(min_ha, 4) if min_ha is not None else "NA",
            "max_HA": round(max_ha, 4) if max_ha is not None else "NA",
            "min_FL": round(min_fl, 4) if min_fl is not None else "NA",
            "max_FL": round(max_fl, 4) if max_fl is not None else "NA",
            "log2fc": log2fc, "log2fc_note": log2fc_note,
            "t_statistic": t_stat if t_stat is not None else "NA",
            "t_pvalue": t_p, "t_note": t_note,
            "mw_statistic": mw_stat if mw_stat is not None else "NA",
            "mw_pvalue": mw_p, "mw_note": mw_note,
            "n_HA_tested_vs_neighbors": ha_nb["tested"],
            "n_HA_sig_vs_neighbors": ha_nb["sig"],
            "pct_HA_sig_vs_neighbors": pct_ha_nb,
            "n_FL_tested_vs_neighbors": fl_nb["tested"],
            "n_FL_sig_vs_neighbors": fl_nb["sig"],
            "pct_FL_sig_vs_neighbors": pct_fl_nb,
        })

    t_bh = benjamini_hochberg([r["t_pvalue"] for r in domain_results if r["t_pvalue"] is not None])
    t_bh_idx = [i for i, r in enumerate(domain_results) if r["t_pvalue"] is not None]
    mw_bh = benjamini_hochberg([r["mw_pvalue"] for r in domain_results if r["mw_pvalue"] is not None])
    mw_bh_idx = [i for i, r in enumerate(domain_results) if r["mw_pvalue"] is not None]
    for i, p in zip(t_bh_idx, t_bh):
        domain_results[i]["t_pvalue_fdr"] = p
    for i, p in zip(mw_bh_idx, mw_bh):
        domain_results[i]["mw_pvalue_fdr"] = p

    def fmt(v, digits=6):
        return "NA" if v is None else (round(v, digits) if isinstance(v, float) else v)

    def sig_flag(bh_p, alpha):
        if bh_p is None:
            return "NA"
        return "yes" if bh_p < alpha else "no"

    for r in domain_results:
        r.setdefault("t_pvalue_fdr", None)
        r.setdefault("mw_pvalue_fdr", None)
        r["t_significant"] = sig_flag(r["t_pvalue_fdr"], args.alpha)
        r["mw_significant"] = sig_flag(r["mw_pvalue_fdr"], args.alpha)
        r["t_pvalue"] = fmt(r["t_pvalue"])
        r["t_pvalue_fdr"] = fmt(r["t_pvalue_fdr"])
        r["mw_pvalue"] = fmt(r["mw_pvalue"])
        r["mw_pvalue_fdr"] = fmt(r["mw_pvalue_fdr"])

    domain_cols = [
        "domain_id", "domain_name", "group", "n_HA", "n_FL",
        "mean_HA", "mean_FL", "median_HA", "median_FL", "min_HA", "max_HA",
        "min_FL", "max_FL", "log2fc", "log2fc_note",
        "t_statistic", "t_pvalue", "t_pvalue_fdr", "t_significant", "t_note",
        "mw_statistic", "mw_pvalue", "mw_pvalue_fdr", "mw_significant", "mw_note",
        "n_HA_tested_vs_neighbors", "n_HA_sig_vs_neighbors", "pct_HA_sig_vs_neighbors",
        "n_FL_tested_vs_neighbors", "n_FL_sig_vs_neighbors", "pct_FL_sig_vs_neighbors",
    ]
    domain_results.sort(key=lambda r: (
        r["mw_pvalue_fdr"] if r["mw_pvalue_fdr"] != "NA" else float("inf")))
    domain_out = f"{args.output_prefix}_domain_level.tsv"
    with open(domain_out, "w") as fh:
        fh.write("\t".join(domain_cols) + "\n")
        for row in domain_results:
            fh.write("\t".join(str(row[c]) for c in domain_cols) + "\n")

    n_sig_domains = sum(1 for r in domain_results if r["mw_significant"] == "yes")
    print(f"{len(domain_results)} domain(s) -> {domain_out}", file=sys.stderr)
    print(f"  {n_sig_domains}/{len(domain_results)} domain(s) significant "
          f"HA-vs-FL (Mann-Whitney, FDR < {args.alpha})", file=sys.stderr)

    # Per-domain coverage: EVERY domain from --domains-file gets a row here,
    # including ones with zero rows in domain_level.tsv, so "why is this
    # domain missing" always has a direct answer instead of a guess.
    # hits_included_in_ha_vs_fl is total_hits_all_groups minus everything
    # excluded above it (wrong group/bad HA/no coords/edge/no score) — it
    # does NOT subtract --alien-threshold, since that threshold never
    # excludes a gene from the HA-vs-FL comparison, only from the neighbor
    # test (hits_below_threshold_not_tested_vs_neighbors is the subset of
    # hits_included_in_ha_vs_fl that the neighbor test skipped).
    coverage_cols = ["domain_id", "domain_name", "total_hits_all_groups",
                     "hits_wrong_group", "hits_bad_host_association",
                     "hits_no_coords", "hits_edge_skipped", "hits_no_score",
                     "hits_included_in_ha_vs_fl",
                     "hits_below_threshold_not_tested_vs_neighbors",
                     "hits_tested_vs_neighbors"]
    coverage_out = f"{args.output_prefix}_domain_coverage.tsv"
    with open(coverage_out, "w") as fh:
        fh.write("\t".join(coverage_cols) + "\n")
        for domain_id, domain_name in target_domains.items():
            d = domain_diag[domain_id]
            n_below = d["below_threshold_not_tested_vs_neighbors"]
            fh.write("\t".join(str(v) for v in [
                domain_id, domain_name, domain_total_hits.get(domain_id, 0),
                d["wrong_group"], d["bad_ha"], d["no_coords"],
                d["edge_skipped"], d["no_score"], d["included"],
                n_below, d["included"] - n_below,
            ]) + "\n")
    print(f"  per-domain coverage (why each domain is/isn't in "
          f"{domain_out}) -> {coverage_out}", file=sys.stderr)


if __name__ == "__main__":
    main()
