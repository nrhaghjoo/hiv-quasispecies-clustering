#!/usr/bin/env python
"""Normalise context-mutation counts by the number of times each reference
triplet occurs.

Each column of the mutation table is named ``<ref_triplet>_<query_triplet>``
and is divided by the ``<ref_triplet>`` column of the triplet table. Only
samples (rows) present in both tables are kept.

Example
-------
python scripts/normalize_counts.py mutation_counts.csv triplet_counts.csv -o normalized_counts.csv
"""

import argparse

import pandas as pd


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("mutation_counts")
    p.add_argument("triplet_counts")
    p.add_argument("-o", "--output", required=True)
    args = p.parse_args(argv)

    mut = pd.read_csv(args.mutation_counts, index_col=0)
    tri = pd.read_csv(args.triplet_counts, index_col=0)
    common = mut.index.intersection(tri.index)
    mut, tri = mut.loc[common], tri.loc[common]
    result = mut.copy()
    for col in mut.columns:
        result[col] = mut[col] / tri[col.split("_")[0]]
    result.sort_index(axis=1).to_csv(args.output)


if __name__ == "__main__":
    main()
