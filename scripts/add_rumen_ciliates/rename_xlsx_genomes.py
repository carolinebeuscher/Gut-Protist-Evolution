#!/usr/bin/env python3
"""
Replaces the "Genome name" column of the genome summary sheet with the new
sample IDs, so later steps see the short IDs.

Input:  genome summary sheet (rep_RCG_450_summary.xlsx) and the rename map
        from generate_sample_ids.py (original_name <tab> new_sample_id)
Output: a new sheet with renamed genomes (the input is left unchanged)

Usage:
    python3 rename_xlsx_genomes.py \
        rep_RCG_450_summary.xlsx \
        genomename_sampleid_key.tsv \
        new_RCG_450_summary.xlsx

Stops if any genome in the sheet is missing from the rename map.
"""

import sys

try:
    import pandas as pd
except ImportError:
    sys.exit("ERROR: run: pip install pandas openpyxl")


def read_rename_map(path):
    mapping = {}
    with open(path) as fh:
        header = fh.readline()  # "original_name\tnew_sample_id"
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            original, new_id = line.split("\t")
            mapping[original] = new_id
    return mapping


def main():
    if len(sys.argv) < 4:
        sys.exit("Usage: rename_xlsx_genomes.py <input.xlsx> "
                  "<rename_map.tsv> <output.xlsx>")

    xlsx_path   = sys.argv[1]
    map_path    = sys.argv[2]
    output_path = sys.argv[3]

    mapping = read_rename_map(map_path)

    df = pd.read_excel(xlsx_path, sheet_name=0, engine="openpyxl")
    if "Genome name" not in df.columns:
        sys.exit(f"ERROR: 'Genome name' column not found in {xlsx_path}. "
                  f"Found columns: {list(df.columns)}")

    original_names = df["Genome name"].astype(str).str.strip()
    missing = sorted(set(original_names) - set(mapping))
    if missing:
        sys.exit(f"ERROR: {len(missing)} 'Genome name' value(s) in {xlsx_path} "
                  f"have no entry in {map_path} — refusing to write a "
                  f"partially-renamed file. Missing: {missing[:10]}"
                  f"{' ...' if len(missing) > 10 else ''}")

    df["Genome name"] = original_names.map(mapping)
    df.to_excel(output_path, sheet_name="Sheet1", index=False)

    print(f"Renamed {len(mapping)} genome names -> {output_path}", file=sys.stderr)
    print(f"  (original {xlsx_path} left untouched)", file=sys.stderr)


if __name__ == "__main__":
    main()
