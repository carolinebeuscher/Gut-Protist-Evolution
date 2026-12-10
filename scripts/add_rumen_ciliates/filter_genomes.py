#!/usr/bin/env python3
"""
Keeps one representative genome per species from the RCG_450 genome summary
sheet: the rows marked "Yes" in its "Representative genome for each species"
column.

Input:  RCG_450_summary.xlsx (columns "Genome name", "Taxonomy" and
        "Representative genome for each species")
Output: the same sheet with only the representative rows

Usage:
    python3 filter_genomes.py \
        RCG_450_summary.xlsx \
        rep_RCG_450_summary.xlsx

Stops if any species (the s__ part of Taxonomy) has more than one "Yes" row.
Species with no "Yes" row are not checked and are simply left out.
"""

import sys

try:
    import pandas as pd
except ImportError:
    sys.exit("ERROR: run: pip install pandas openpyxl")

REP_COL = "Representative genome for each species"


def main():
    if len(sys.argv) != 3:
        sys.exit("Usage: filter_genomes.py <input.xlsx> "
                  "<output.xlsx>")

    xlsx_path   = sys.argv[1]
    output_path = sys.argv[2]

    df = pd.read_excel(xlsx_path, sheet_name=0, engine="openpyxl")

    for col in (REP_COL, "Taxonomy", "Genome name"):
        if col not in df.columns:
            sys.exit(f"ERROR: missing expected column '{col}' in {xlsx_path}. "
                      f"Found columns: {list(df.columns)}")

    filtered = df[df[REP_COL] == "Yes"].copy()
    if filtered.empty:
        sys.exit(f"ERROR: no rows with {REP_COL!r} == 'Yes' found in {xlsx_path}")

    species = filtered["Taxonomy"].str.extract(r"s__([^;]+)")[0].str.strip()
    counts = species.value_counts()
    dupes = counts[counts > 1]
    if not dupes.empty:
        sys.exit(f"ERROR: {len(dupes)} species have more than one "
                  f"'{REP_COL}' == 'Yes' row — expected exactly one per "
                  f"species: {dupes.to_dict()}")

    filtered.to_excel(output_path, sheet_name="Sheet1", index=False)

    print(f"Kept {len(filtered)}/{len(df)} rows (one representative genome "
          f"per species) -> {output_path}", file=sys.stderr)


if __name__ == "__main__":
    main()
