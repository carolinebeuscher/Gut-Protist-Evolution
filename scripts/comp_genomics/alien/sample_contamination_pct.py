#!/usr/bin/env python3
"""
Calculates, for each sample, the percent of its contigs and of its genes
that contig_alien_qc.py flagged as possible contamination.

Percentages only count contigs that made it into the summary (>= --min-genes
in contig_alien_qc.py), not every contig in the genome.

Input:  contig_qc_summary.tsv (contig_alien_qc.py)
Output: TSV: sample, total_contigs, flagged_contigs, pct_contigs_flagged,
        total_genes, flagged_genes, pct_genes_flagged

Usage:
    python3 sample_contamination_pct.py \
        --summary contig_qc_summary.tsv \
        --output  sample_contamination_summary.tsv


"""

import argparse
import csv
import sys
from collections import defaultdict


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--summary", required=True,
                        help="contig_qc_summary.tsv from contig_alien_qc.py")
    parser.add_argument("--output", required=True,
                        help="Output TSV path")
    return parser.parse_args()


def main():
    args = parse_args()

    # sample -> {total_contigs, flagged_contigs, total_genes, flagged_genes}
    stats = defaultdict(lambda: {"total_contigs": 0, "flagged_contigs": 0,
                                  "total_genes": 0, "flagged_genes": 0})

    with open(args.summary) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            sample = row["sample"]
            n_genes = int(row["n_genes"])
            flagged = row["flagged"] == "yes"

            s = stats[sample]
            s["total_contigs"] += 1
            s["total_genes"] += n_genes
            if flagged:
                s["flagged_contigs"] += 1
                s["flagged_genes"] += n_genes

    rows = []
    for sample, s in stats.items():
        pct_genes = 100 * s["flagged_genes"] / s["total_genes"] if s["total_genes"] else 0.0
        pct_contigs = 100 * s["flagged_contigs"] / s["total_contigs"] if s["total_contigs"] else 0.0
        rows.append({
            "sample": sample,
            "total_contigs": s["total_contigs"],
            "flagged_contigs": s["flagged_contigs"],
            "pct_contigs_flagged": round(pct_contigs, 2),
            "total_genes": s["total_genes"],
            "flagged_genes": s["flagged_genes"],
            "pct_genes_flagged": round(pct_genes, 2),
        })

    rows.sort(key=lambda r: r["pct_contigs_flagged"], reverse=True)

    out_cols = ["sample", "total_contigs", "flagged_contigs", "pct_contigs_flagged",
                "total_genes", "flagged_genes", "pct_genes_flagged"]
    with open(args.output, "w") as fh:
        fh.write("\t".join(out_cols) + "\n")
        for row in rows:
            fh.write("\t".join(str(row[c]) for c in out_cols) + "\n")

    print(f"Done. {len(rows)} sample(s) -> {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
