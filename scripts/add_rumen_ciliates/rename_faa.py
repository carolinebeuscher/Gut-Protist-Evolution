#!/usr/bin/env python3
"""
Copies each new genome's proteome into the project, renamed to its sample ID.
Only genomes in the rename map are copied, so only the representative ones.

Input:  rename map from generate_sample_ids.py (original_name <tab>
        new_sample_id) and the folder of downloaded <original_name>.faa files
Output: <new_sample_id>.faa for each genome in the output folder

Usage:
    python3 rename_faa.py \
        genomename_sampleid_key.tsv \
        path/to/RCG_450.pep \
        path/to/output_faa_dir

Looks for each file by its original name, then with "_" replaced by "-".
Genomes with no file are listed as a warning. The source folder is not
changed.
"""

import os
import shutil
import sys


def read_rename_map(path):
    mapping = []
    with open(path) as fh:
        fh.readline()  # header: original_name\tnew_sample_id
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            original, new_id = line.split("\t")
            mapping.append((original, new_id))
    return mapping


def find_source_faa(source_dir, original_name):
    for candidate in (original_name, original_name.replace("_", "-")):
        path = os.path.join(source_dir, candidate + ".faa")
        if os.path.isfile(path):
            return path
    return None


def main():
    if len(sys.argv) != 4:
        sys.exit("Usage: rename_faa.py <rename_map.tsv> "
                  "<source_faa_dir> <output_faa_dir>")

    map_path   = sys.argv[1]
    source_dir = sys.argv[2]
    output_dir = sys.argv[3]

    mapping = read_rename_map(map_path)
    os.makedirs(output_dir, exist_ok=True)

    copied, missing = [], []
    for original_name, new_id in mapping:
        src = find_source_faa(source_dir, original_name)
        if src is None:
            missing.append(original_name)
            continue
        dst = os.path.join(output_dir, f"{new_id}.faa")
        shutil.copy2(src, dst)
        copied.append((original_name, new_id))

    print(f"Copied {len(copied)}/{len(mapping)} .faa files -> {output_dir}",
          file=sys.stderr)

    if missing:
        print(f"\nWARNING: {len(missing)} genome(s) had no matching .faa file "
              f"in {source_dir} (tried both the original name and its "
              f"underscore-to-hyphen form):", file=sys.stderr)
        for name in missing:
            print(f"  {name}", file=sys.stderr)


if __name__ == "__main__":
    main()
