#!/usr/bin/env python3
"""
For one sample, ranks the GTF/GFF3 feature type + ID attribute combinations
by how well their IDs match that sample's real gene IDs, to pick the right
options for extract_gtf_coords.py / extract_gff3_coords.py.

Input:  one sample's GTF/GFF3 file, that sample's *_interprosum.tsv, sample
        name
Output: ranked table of combinations and their match fraction, written to
        stdout (progress to stderr)

Usage:
    python3 coord_groupings.py \
        --gtf-gff     Aign.gtf \
        --interprosum Aign_interprosum.tsv \
        --sample      Aign \
        [--top-n 15] [--strip-prefixes cds- rna- gene- mrna- transcript-]
"""

import argparse
import csv
import re
import sys
from collections import defaultdict


GTF_ATTR_RE = re.compile(r'\S+\s+"[^"]*"')
GFF3_ATTR_RE = re.compile(r'[^=;\s]+=[^;]*')
GTF_PARSE_RE = re.compile(r'(\S+)\s+"([^"]*)"')
GFF3_PARSE_RE = re.compile(r'([^=;\s]+)=([^;]*)')

DEFAULT_STRIP_PREFIXES = ["cds-", "rna-", "gene-", "mrna-", "transcript-"]


def parse_args():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--gtf-gff", required=True,
                        help="Path to ONE sample's raw GTF/GFF3 file")
    parser.add_argument("--interprosum", required=True,
                        help="That same sample's {sample}_interprosum.tsv "
                             "(reads the 'Gene' column as the real ID list)")
    parser.add_argument("--sample", required=True,
                        help="Sample name, used for the --prefix-sample trial")
    parser.add_argument("--top-n", type=int, default=15,
                        help="How many top-scoring combinations to print "
                             "(default: 15)")
    parser.add_argument("--strip-prefixes", nargs="*",
                        default=DEFAULT_STRIP_PREFIXES,
                        help="Prefixes to try stripping from each candidate "
                             f"ID (default: {DEFAULT_STRIP_PREFIXES})")
    return parser.parse_args()


def detect_syntax(gtf_gff_path, n_lines_to_check=5):
    """Returns 'gtf' or 'gff3' by majority vote, same approach as
    classify_gtf_gff3_paths.py."""
    gtf_votes = gff3_votes = checked = 0
    with open(gtf_gff_path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            attr_str = fields[8]
            is_gtf = bool(GTF_ATTR_RE.search(attr_str))
            is_gff3 = bool(GFF3_ATTR_RE.search(attr_str)) and not is_gtf
            if is_gtf:
                gtf_votes += 1
            elif is_gff3:
                gff3_votes += 1
            checked += 1
            if checked >= n_lines_to_check:
                break
    return "gtf" if gtf_votes >= gff3_votes else "gff3"


def load_real_ids(interprosum_path):
    with open(interprosum_path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        if "Gene" not in (reader.fieldnames or []):
            sys.exit(f"ERROR: no 'Gene' column in {interprosum_path}.\n"
                     f"  Available columns: {reader.fieldnames}")
        return {row["Gene"].strip() for row in reader if row.get("Gene", "").strip()}


def rank_combinations(gtf_gff_path, real_ids, sample, strip_prefixes,
                      syntax=None, log=lambda msg: None):
    """
    Scans gtf_gff_path once and scores every (feature_type, id_attribute,
    transform) combination against real_ids (a set of real gene IDs, e.g.
    from load_real_ids()).

    syntax: pass "gtf" or "gff3" to skip auto-detection (e.g. when the
    caller already knows it); None auto-detects via detect_syntax().
    log: called with progress strings (default: discarded; pass e.g.
    `lambda m: print(m, file=sys.stderr)` for CLI-style progress output).

    Returns (syntax, n_lines_scanned, sorted_results) where sorted_results
    is a list of (frac, feature_type, id_attribute, transform, n_distinct,
    n_matched, example_matched, example_unmatched, example_missed) tuples,
    sorted by frac descending. Empty list if the file has no usable lines.
    """
    if syntax is None:
        syntax = detect_syntax(gtf_gff_path)
    attr_re = GTF_PARSE_RE if syntax == "gtf" else GFF3_PARSE_RE
    log(f"Detected {gtf_gff_path} as {syntax.upper()} attribute syntax "
        f"(majority vote over first data lines)")

    # candidates[feature_type][id_attribute] = list of raw ID values seen
    candidates = defaultdict(lambda: defaultdict(list))
    n_lines = 0
    with open(gtf_gff_path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            n_lines += 1
            feature_type = fields[2]
            attrs = dict(attr_re.findall(fields[8]))
            for key, value in attrs.items():
                if value:
                    candidates[feature_type][key].append(value)

    log(f"Scanned {n_lines} data line(s); found feature type(s): "
        f"{sorted(candidates.keys())}")

    def score(id_list, prefix_mode):
        if prefix_mode == "none":
            ids = id_list
        elif prefix_mode == "prefix_sample":
            ids = [f"{sample}_{v}" for v in id_list]
        else:  # strip:<prefix>
            prefix = prefix_mode.split(":", 1)[1]
            ids = [v[len(prefix):] if v.startswith(prefix) else v for v in id_list]
        distinct = set(ids)
        matched = distinct & real_ids
        unmatched = distinct - real_ids
        missed = real_ids - distinct
        frac = len(matched) / len(real_ids) if real_ids else 0.0
        return frac, len(distinct), len(matched), sorted(matched)[:2], \
               sorted(unmatched)[:2], sorted(missed)[:2]

    results = []
    for feature_type, by_attr in candidates.items():
        for id_attribute, id_list in by_attr.items():
            prefix_modes = ["none", "prefix_sample"] + \
                [f"strip:{p}" for p in strip_prefixes]
            for mode in prefix_modes:
                frac, n_distinct, n_matched, ex_matched, ex_unmatched, ex_missed = \
                    score(id_list, mode)
                results.append((frac, feature_type, id_attribute, mode,
                               n_distinct, n_matched, ex_matched, ex_unmatched,
                               ex_missed))

    results.sort(key=lambda r: -r[0])
    return syntax, n_lines, results


def main():
    args = parse_args()

    real_ids = load_real_ids(args.interprosum)
    print(f"Loaded {len(real_ids)} real gene ID(s) from {args.interprosum}",
          file=sys.stderr)

    syntax, _, results = rank_combinations(
        args.gtf_gff, real_ids, args.sample, args.strip_prefixes,
        log=lambda msg: print(msg, file=sys.stderr))

    print(f"\nTop {min(args.top_n, len(results))} combination(s) by match "
          f"fraction against {args.interprosum}'s Gene column:\n")
    # "syntax" is included as a real column (not just logged to stderr) so
    # this table can be parsed directly by another tool (e.g. a bash batch
    # wrapper) without having to scrape free-text progress messages.
    header = ["syntax", "match_frac", "feature_type", "id_attribute",
              "transform", "n_distinct_ids", "n_matched", "example_matched",
              "example_unmatched_candidate", "example_missed_real_id"]
    print("\t".join(header))
    for frac, ftype, attr, mode, n_distinct, n_matched, ex_m, ex_u, ex_miss in \
            results[:args.top_n]:
        mode_label = mode if mode in ("none", "prefix_sample") else mode
        print("\t".join([
            syntax, f"{frac:.1%}", ftype, attr, mode_label, str(n_distinct),
            str(n_matched), str(ex_m), str(ex_u), str(ex_miss),
        ]))

    best = results[0] if results else None
    if best and best[0] < 0.5:
        print(f"\nWARNING: even the best combination only matches "
              f"{best[0]:.1%} of real IDs — this sample may need a genuinely "
              f"different source file (like Tbat/Mcol), not just a different "
              f"--feature-type/--id-attribute.", file=sys.stderr)


if __name__ == "__main__":
    main()
