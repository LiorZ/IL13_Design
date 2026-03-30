#!/usr/bin/env python3
"""Extract passing backbone scaffolds from filter results.

Reads a filter_results.csv produced by filter_backbones.py, identifies rows
where all_pass=True, and copies the corresponding CIF files to an output
directory.

Usage:
    python scripts/extract_passing_scaffolds.py \
        --filter-csv Length_50/filter_results.csv \
        --input-dir Length_50/intermediate_designs \
        --output-dir Length_50/passing_scaffolds
"""

import argparse
import shutil
from pathlib import Path

import pandas as pd


def main():
    parser = argparse.ArgumentParser(
        description="Extract passing backbone scaffolds from filter results.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--filter-csv", type=Path, required=True,
        help="CSV file from filter_backbones.py with filter results.",
    )
    parser.add_argument(
        "--input-dir", type=Path, required=True,
        help="Directory containing the original CIF files.",
    )
    parser.add_argument(
        "--output-dir", type=Path, required=True,
        help="Directory to copy passing CIF files into.",
    )
    args = parser.parse_args()

    df = pd.read_csv(args.filter_csv)
    total = len(df)
    passing = df[df["all_pass"] == True]
    n_pass = len(passing)

    print(f"Filter results: {n_pass}/{total} passing ({100 * n_pass / total:.2f}%)")

    args.output_dir.mkdir(parents=True, exist_ok=True)
    copied = 0
    missing = 0

    for _, row in passing.iterrows():
        filename = row["file"]
        src = args.input_dir / filename
        dst = args.output_dir / filename
        if src.exists():
            shutil.copy2(src, dst)
            copied += 1
        else:
            print(f"  WARNING: {src} not found, skipping")
            missing += 1

    print(f"\nCopied {copied} passing scaffolds to {args.output_dir}")
    if missing:
        print(f"  {missing} files were missing")

    # Print per-filter pass rates
    filter_cols = [c for c in df.columns if c.endswith("_pass") and c != "all_pass"]
    print(f"\nPer-filter pass rates:")
    for col in filter_cols:
        n = df[col].sum()
        print(f"  {col:30s}: {int(n):5d}/{total} ({100 * n / total:.1f}%)")
    print(f"  {'all_pass':30s}: {n_pass:5d}/{total} ({100 * n_pass / total:.1f}%)")


if __name__ == "__main__":
    main()
