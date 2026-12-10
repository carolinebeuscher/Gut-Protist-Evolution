#!/usr/bin/env python3
"""
Filters contigs to remove based on per-sample contamination summary and contig QC summary
    - on genomes where <10% of contigs were flagged, remove the flagged contigs

Genomes at or above --pct-threshold are excluded outright (written to --excluded-samples-output)

Only filtering genomes that are mostly clean already

Genomes below --pct-threshold have their individual flagged contigs written
to --contigs-to-remove-output (sample\\tcontig), one row per flagged contig —
everything else in that genome is left alone.

Input:  contig_qc_summary.tsv (contig_alien_qc.py),
        sample_contamination_summary.tsv (sample_contamination_pct.py)
Output: contigs_to_remove.tsv (sample<TAB>contig) and excluded_samples.txt
        (one sample per line)

Usage:
    python3 contigs_to_remove.py \
        --contig-summary           contig_qc_summary.tsv \
        --sample-summary           sample_contamination_summary.tsv \
        --contigs-to-remove-output contigs_to_remove.tsv \
        --excluded-samples-output  excluded_samples.txt \
        [--pct-threshold 10]
"""

import argparse
import csv
import sys


def parse_args():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--contig-summary", required=True,
                        help="contig_qc_summary.tsv from contig_alien_qc.py")
    parser.add_argument("--sample-summary", required=True,
                        help="sample_contamination_summary.tsv from "
                             "sample_contamination_pct.py (needs pct_contigs_flagged)")
    parser.add_argument("--pct-threshold", type=float, default=10.0,
                        help="Samples with pct_contigs_flagged >= this are excluded "
                             "entirely rather than partially cleaned (default: 10)")
    parser.add_argument("--contigs-to-remove-output", required=True,
                        help="Output TSV: sample\\tcontig, one row per flagged "
                             "contig to remove (only for samples under threshold)")
    parser.add_argument("--excluded-samples-output", required=True,
                        help="Output text file: one sample name per line, samples "
                             "at/above --pct-threshold")
    return parser.parse_args()


def main():
    args = parse_args()

    excluded_samples = set()
    with open(args.sample_summary) as f:
        reader = csv.DictReader(f, delimiter="\t")
        if "pct_contigs_flagged" not in (reader.fieldnames or []):
            sys.exit(f"ERROR: {args.sample_summary} has no pct_contigs_flagged "
                     f"column — re-run sample_contamination_pct.py with the "
                     f"updated script")
        for row in reader:
            if float(row["pct_contigs_flagged"]) >= args.pct_threshold:
                excluded_samples.add(row["sample"])

    with open(args.excluded_samples_output, "w") as fh:
        for sample in sorted(excluded_samples):
            fh.write(sample + "\n")
    print(f"{len(excluded_samples)} sample(s) at/above {args.pct_threshold}% "
          f"contigs flagged -> excluded entirely, see "
          f"{args.excluded_samples_output}", file=sys.stderr)

    n_removed = 0
    n_samples_cleaned = set()
    with open(args.contig_summary) as f, open(args.contigs_to_remove_output, "w") as out:
        out.write("sample\tcontig\n")
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            sample = row["sample"]
            if sample in excluded_samples:
                continue
            if row["flagged"] == "yes":
                out.write(f"{sample}\t{row['contig']}\n")
                n_removed += 1
                n_samples_cleaned.add(sample)

    print(f"{n_removed} flagged contig(s) across {len(n_samples_cleaned)} "
          f"sample(s) -> {args.contigs_to_remove_output}", file=sys.stderr)


if __name__ == "__main__":
    main()
