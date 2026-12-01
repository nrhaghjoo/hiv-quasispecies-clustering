#!/usr/bin/env python
"""Stack many CSV files with the same kind of content into one (missing values -> 0).

Examples
--------
python scripts/merge_csv.py "mutation_counts/*triplet_counts.csv" -o triplet_counts_all.csv
python scripts/merge_csv.py "chosen_clusters/*/labels.csv" -o labels_all.csv
python scripts/merge_csv.py "hypermut/*summary.csv" -o ALL_summary.csv
"""

import argparse
import glob

import pandas as pd


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("pattern", help="glob pattern, quoted")
    p.add_argument("-o", "--output", required=True)
    args = p.parse_args(argv)
    files = sorted(glob.glob(args.pattern))
    if not files:
        raise SystemExit(f"no files match {args.pattern}")
    pd.concat([pd.read_csv(f) for f in files], ignore_index=True).fillna(0).to_csv(args.output, index=False)
    print(f"merged {len(files)} files into {args.output}")


if __name__ == "__main__":
    main()
