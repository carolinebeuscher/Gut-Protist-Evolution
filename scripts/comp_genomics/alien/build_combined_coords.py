#!/usr/bin/env python3
"""
Builds one combined gene-coordinates table for all samples, picking the right
extraction method for each (MetaEuk GFF, or the best-matching GTF/GFF3
options).

Input:  sample names, per-sample coordinate files, *_interprosum.tsv and
        gene_prediction.done files (given as {sample} path templates)
Output: in --outdir: combined_coords.tsv, coord_choice_summary.tsv,
        needs_manual_review.txt

Usage:
    python3 build_combined_coords.py \
        --samples Accas Achyp ... \
        --predicted-samples Darum ... \
        --coords-template      out/coordinates/{sample}.coords \
        --interprosum-template out/interproscan/{sample}/{sample}_interprosum.tsv \
        --gp-done-template     out/gene_prediction/{sample}/gene_prediction.done \
        --outdir out/comparative_genomics/alien/coords \
        [--min-match-frac 0.8]

Samples whose best option matches less than --min-match-frac of their real
gene IDs are left out and listed in needs_manual_review.txt.
"""

import argparse
import os
import sys

# Sibling scripts in this directory are used as libraries
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import extract_gff3_coords                          # noqa: E402
import extract_gtf_coords                           # noqa: E402
import extract_gff_coords                   # noqa: E402
from coord_groupings import (            # noqa: E402
    DEFAULT_STRIP_PREFIXES, load_real_ids, rank_combinations)


def parse_args():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--samples", nargs="+", required=True,
                    help="All samples to extract coordinates for")
    ap.add_argument("--predicted-samples", nargs="*", default=[],
                    help="Subset of --samples whose coordinates came from "
                         "gene prediction (BRAKER/MetaEuk)")
    ap.add_argument("--coords-template", required=True,
                    help="Path template containing {sample}")
    ap.add_argument("--interprosum-template", required=True,
                    help="Path template containing {sample}")
    ap.add_argument("--gp-done-template", required=True,
                    help="gene_prediction.done path template containing {sample}")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--min-match-frac", type=float, default=0.8,
                    help="Minimum fraction of interprosum Gene IDs the best "
                         "combination must match (default: 0.8)")
    return ap.parse_args()


def predictor_tool(done_path):
    """'braker' / 'metaeuk' from a gene_prediction.done file, else ''."""
    try:
        with open(done_path) as fh:
            for line in fh:
                if line.startswith("tool="):
                    return line.strip().split("=", 1)[1]
    except OSError:
        pass
    return ""


def extract_with_combo(path, syntax, feature_type, id_attribute, transform, sample):
    """Run the GTF or GFF3 extractor with the chosen combination.
    Returns {gene_id: (contig, start, end, strand)}."""
    strip_prefix = transform.split(":", 1)[1] if transform.startswith("strip:") else None
    if syntax == "gtf":
        coords = extract_gtf_coords.extract_coords(path, feature_type, id_attribute)
        if strip_prefix:
            coords = {(g[len(strip_prefix):] if g.startswith(strip_prefix) else g): v
                      for g, v in coords.items()}
    else:
        coords = extract_gff3_coords.extract_coords(
            path, feature_type, id_attribute, strip_prefix)
    if transform == "prefix_sample":
        coords = {f"{sample}_{g}": v for g, v in coords.items()}
    return coords


def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    predicted = set(args.predicted_samples)

    combined_path = os.path.join(args.outdir, "combined_coords.tsv")
    summary_path = os.path.join(args.outdir, "coord_choice_summary.tsv")
    review_path = os.path.join(args.outdir, "needs_manual_review.txt")

    n_ok = n_review = 0
    with open(combined_path, "w") as out, \
         open(summary_path, "w") as summ, \
         open(review_path, "w") as review:
        out.write("sample\tgene_id\tcontig\tstart\tend\tstrand\n")
        summ.write("sample\tsource\tsyntax\tfeature_type\tid_attribute\t"
                   "transform\tmatch_frac\tn_genes\tcoords_path\n")
        review.write("sample\tcoords_path\treason\n")

        for sample in args.samples:
            path = args.coords_template.format(sample=sample)
            if not os.path.isfile(path):
                review.write(f"{sample}\t{path}\tcoordinate file not found\n")
                n_review += 1
                continue

            source = "provided"
            if sample in predicted:
                source = predictor_tool(args.gp_done_template.format(sample=sample)) or "predicted"

            if source == "metaeuk":
                coords = extract_gff_coords.extract_coords(path)
                syntax, ftype, attr, transform, frac = (
                    "metaeuk_gff", "all", "Target_ID|contig|strand|score", "none", "NA")
            else:
                ipr_path = args.interprosum_template.format(sample=sample)
                if not os.path.isfile(ipr_path):
                    review.write(f"{sample}\t{path}\tno interprosum file ({ipr_path})\n")
                    n_review += 1
                    continue
                real_ids = load_real_ids(ipr_path)
                syntax, _, results = rank_combinations(
                    path, real_ids, sample, DEFAULT_STRIP_PREFIXES)
                if not results:
                    review.write(f"{sample}\t{path}\tno usable GTF/GFF lines\n")
                    n_review += 1
                    continue
                best = results[0]
                frac, ftype, attr, transform = best[0], best[1], best[2], best[3]
                if frac < args.min_match_frac:
                    review.write(f"{sample}\t{path}\tbest combination "
                                 f"({syntax} {ftype}/{attr}/{transform}) matched only "
                                 f"{frac:.1%} of interprosum Gene IDs "
                                 f"(< {args.min_match_frac:.0%})\n")
                    n_review += 1
                    continue
                coords = extract_with_combo(path, syntax, ftype, attr, transform, sample)
                frac = f"{frac:.1%}"

            for gene_id, (contig, start, end, strand) in coords.items():
                out.write(f"{sample}\t{gene_id}\t{contig}\t{start}\t{end}\t{strand}\n")
            summ.write(f"{sample}\t{source}\t{syntax}\t{ftype}\t{attr}\t"
                       f"{transform}\t{frac}\t{len(coords)}\t{path}\n")
            print(f"  {sample}: {len(coords)} genes ({source}, {syntax} "
                  f"{ftype}/{attr}/{transform}, match {frac})", file=sys.stderr)
            n_ok += 1

    print(f"\nDone. {n_ok} sample(s) -> {combined_path}", file=sys.stderr)
    if n_review:
        print(f"  {n_review} sample(s) need manual review -> {review_path}",
              file=sys.stderr)


if __name__ == "__main__":
    main()
