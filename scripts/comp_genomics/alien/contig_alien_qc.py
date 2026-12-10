#!/usr/bin/env python3
"""
Contamination QC: averages alien scores per contig and flags contigs whose
average is high (a whole foreign contig, e.g. bacterial, rather than a few
transferred genes).

Input:  text file listing *_alien.tsv paths; optional gene-to-contig map
        (e.g. combined_coords.tsv)
Output: contig TSV: sample, contig, n_genes, avg/median/min/max alien score,
        genes above --gene-threshold, flagged (yes/no); optional per-sample
        coverage TSV

Usage:
    python3 contig_alien_qc.py \
        --alien-files alien_tsv_paths.txt \
        --output      contig_qc_summary.tsv \
        [--delimiter "|"] [--contig-field 2] \
        [--gene-contig-map combined_coords.tsv] [--map-first] \
        [--min-genes 3] [--gene-threshold 0.2] [--flag-threshold 0.5] \
        [--sample-coverage-output sample_coverage.tsv]

The contig is parsed from the gene ID (--delimiter/--contig-field; default
suits MetaEuk IDs), so run once per ID convention. Contigs with fewer than
--min-genes genes are skipped; use --sample-coverage-output to see why a
sample is missing.
"""

import argparse
import csv
import os
import statistics
import sys
from collections import defaultdict


def parse_args():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--alien-files", required=True,
                        help="Text file with paths to {sample}_alien.tsv files "
                             "(one per line) — only the samples you want QC'd, "
                             "e.g. just the ciliates group")
    parser.add_argument("--output", required=True,
                        help="Output TSV path — one row per (sample, contig)")
    parser.add_argument("--delimiter", default="|",
                        help="Character gene IDs are split on to find the contig "
                             "field (default: '|', MetaEuk's convention). Use '.' "
                             "for xlsx-onboarded SAG/MAG genomes, e.g. "
                             "'genome.k141_12345.3'")
    parser.add_argument("--contig-field", type=int, default=2,
                        help="1-indexed --delimiter-separated field in the gene ID "
                             "that holds the contig/chromosome ID (default: 2, "
                             "matching MetaEuk's accession|contig|strand|length "
                             "convention)")
    parser.add_argument("--gene-contig-map", default=None,
                        help="Optional TSV (sample\\tgene_id\\tcontig) from "
                             "extract_braker_gene_contigs.py, used as a fallback for "
                             "gene IDs that don't have enough pipe-delimited fields "
                             "(e.g. BRAKER's 'g1.t1'-style IDs)")
    parser.add_argument("--map-first", action="store_true",
                        help="Look each gene up in --gene-contig-map first and "
                             "only parse the gene ID if it isn't there. Use with "
                             "the workflow's combined_coords.tsv so the contigs "
                             "match the ones filter_clean_interpro.py removes")
    parser.add_argument("--min-genes", type=int, default=3,
                        help="Minimum genes on a contig to report it (avoids "
                             "over-interpreting a 1-2 gene contig; default: 3)")
    parser.add_argument("--gene-threshold", type=float, default=0.2,
                        help="Per-gene alien_score threshold used to count how many "
                             "individual genes on the contig also individually look "
                             "alien (default: 0.2, matching config['alien_threshold'])")
    parser.add_argument("--flag-threshold", type=float, default=0.5,
                        help="Contig-level average alien_score above which a contig "
                             "is flagged as a contamination candidate (default: 0.5 "
                             "— a starting point, tune based on what you see)")
    parser.add_argument("--sample-coverage-output", default=None,
                        help="Optional TSV path: one row per input sample, showing "
                             "genes seen/resolved/unparsed and contigs before/after "
                             "the --min-genes filter — use this to see why a sample "
                             "is missing from --output")
    return parser.parse_args()


def load_gene_contig_map(path):
    """Returns {(sample, gene_id): contig} from extract_braker_gene_contigs.py's output."""
    mapping = {}
    with open(path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            mapping[(row["sample"], row["gene_id"])] = row["contig"]
    return mapping


def main():
    args = parse_args()

    with open(args.alien_files) as f:
        alien_paths = [l.strip() for l in f if l.strip()]

    gene_contig_map = {}
    if args.gene_contig_map:
        gene_contig_map = load_gene_contig_map(args.gene_contig_map)
        print(f"Loaded {len(gene_contig_map)} gene->contig mapping(s) from "
              f"{args.gene_contig_map}", file=sys.stderr)

    # {(sample, contig): [alien_score, ...]}
    contig_scores = defaultdict(list)
    n_from_pipe = n_from_map = n_unparsed = 0

    # Per-sample coverage tracking, so a sample that ends up with zero
    # reported contigs is traceable instead of silently vanishing.
    sample_genes_seen     = defaultdict(int)
    sample_genes_resolved = defaultdict(int)
    sample_genes_unparsed = defaultdict(int)
    all_samples_seen = []

    for alien_path in alien_paths:
        sample = os.path.basename(alien_path).replace("_alien.tsv", "")
        all_samples_seen.append(sample)
        if not os.path.exists(alien_path):
            print(f"WARNING: {alien_path} not found — skipping", file=sys.stderr)
            continue

        with open(alien_path) as f:
            reader = csv.DictReader(f, delimiter="\t")
            for row in reader:
                gene = row.get("query", "").strip()
                score_str = row.get("alien_score", "").strip()
                if not gene or not score_str:
                    continue
                try:
                    score = float(score_str)
                except ValueError:
                    continue

                sample_genes_seen[sample] += 1

                fields = gene.split(args.delimiter)
                mapped = gene_contig_map.get((sample, gene))
                if args.map_first and mapped is not None:
                    contig = mapped
                    n_from_map += 1
                elif len(fields) >= args.contig_field:
                    contig = fields[args.contig_field - 1]
                    n_from_pipe += 1
                elif mapped is not None:
                    contig = mapped
                    n_from_map += 1
                else:
                    n_unparsed += 1
                    sample_genes_unparsed[sample] += 1
                    continue

                sample_genes_resolved[sample] += 1
                contig_scores[(sample, contig)].append(score)

    print(f"Contigs resolved: {n_from_pipe} from gene ID, {n_from_map} from "
          f"--gene-contig-map", file=sys.stderr)
    if n_unparsed:
        print(f"WARNING: {n_unparsed} gene ID(s) had no contig from either the "
              f"pipe-delimited parse or --gene-contig-map — check --contig-field "
              f"and that --gene-contig-map covers these samples", file=sys.stderr)

    # Per-sample contig counts, before and after the --min-genes filter
    sample_contigs_total    = defaultdict(int)
    sample_contigs_reported = defaultdict(int)
    for (sample, contig), scores in contig_scores.items():
        sample_contigs_total[sample] += 1
        if len(scores) >= args.min_genes:
            sample_contigs_reported[sample] += 1

    rows = []
    for (sample, contig), scores in contig_scores.items():
        if len(scores) < args.min_genes:
            continue
        avg = sum(scores) / len(scores)
        median = statistics.median(scores)
        n_above = sum(1 for s in scores if s >= args.gene_threshold)
        rows.append({
            "sample": sample, "contig": contig,
            "n_genes": len(scores),
            "avg_alien_score": round(avg, 4),
            "median_alien_score": round(median, 4),
            "min_alien_score": round(min(scores), 4),
            "max_alien_score": round(max(scores), 4),
            "n_genes_above_gene_threshold": n_above,
            "pct_genes_above_gene_threshold": round(100 * n_above / len(scores), 1),
            "flagged": "yes" if avg >= args.flag_threshold else "no",
        })

    rows.sort(key=lambda r: r["avg_alien_score"], reverse=True)

    out_cols = ["sample", "contig", "n_genes", "avg_alien_score",
                "median_alien_score", "min_alien_score", "max_alien_score",
                "n_genes_above_gene_threshold", "pct_genes_above_gene_threshold",
                "flagged"]
    with open(args.output, "w") as fh:
        fh.write("\t".join(out_cols) + "\n")
        for row in rows:
            fh.write("\t".join(str(row[c]) for c in out_cols) + "\n")

    n_flagged = sum(1 for r in rows if r["flagged"] == "yes")
    print(f"\nDone. {len(rows)} contig(s) (with >= {args.min_genes} genes) "
          f"-> {args.output}", file=sys.stderr)
    print(f"      {n_flagged} contig(s) flagged with avg_alien_score >= "
          f"{args.flag_threshold}", file=sys.stderr)

    # Samples that produced zero reported contigs are otherwise invisible —
    # they just never appear in --output with no indication why.
    covered_samples = {r["sample"] for r in rows}
    missing_samples = [s for s in dict.fromkeys(all_samples_seen) if s not in covered_samples]
    if missing_samples:
        print(f"\nWARNING: {len(missing_samples)}/{len(set(all_samples_seen))} "
              f"input sample(s) have ZERO contigs in {args.output}: "
              f"{missing_samples}", file=sys.stderr)
        print("  (see --sample-coverage-output for why — 0 genes resolved, "
              "or every contig had < --min-genes genes)", file=sys.stderr)

    if args.sample_coverage_output:
        cov_cols = ["sample", "n_genes_seen", "n_genes_resolved",
                    "n_genes_unparsed", "n_contigs_total", "n_contigs_reported"]
        with open(args.sample_coverage_output, "w") as fh:
            fh.write("\t".join(cov_cols) + "\n")
            for sample in dict.fromkeys(all_samples_seen):
                fh.write("\t".join(str(v) for v in [
                    sample,
                    sample_genes_seen.get(sample, 0),
                    sample_genes_resolved.get(sample, 0),
                    sample_genes_unparsed.get(sample, 0),
                    sample_contigs_total.get(sample, 0),
                    sample_contigs_reported.get(sample, 0),
                ]) + "\n")
        print(f"      Per-sample coverage -> {args.sample_coverage_output}",
              file=sys.stderr)


if __name__ == "__main__":
    main()
