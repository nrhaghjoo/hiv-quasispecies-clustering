#!/usr/bin/env python
"""Count sequences per cluster for every epsilon of every sample.

Reads ``<root>/<sample>/<eps>/cluster_<label>_*.fasta`` and writes
``<root>/<sample>/<sample>_member_count.csv`` with one row per epsilon.

Example
-------
python scripts/count_cluster_members.py ClusterCV/
"""

import argparse
import os

import pandas as pd


def count_members(fasta_path):
    with open(fasta_path) as fh:
        return sum(1 for line in fh if line.startswith(">"))


def subfolders(root):
    return sorted(os.path.join(root, f) for f in os.listdir(root) if os.path.isdir(os.path.join(root, f)))


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("root", help="folder with one sub-folder per sample")
    args = p.parse_args(argv)

    for sample_dir in subfolders(args.root):
        sample = os.path.basename(sample_dir)
        rows = []
        for eps_dir in subfolders(sample_dir):
            counts = {}
            for f in sorted(os.listdir(eps_dir)):
                if f.endswith(".fasta"):
                    counts[f.split("_")[1]] = count_members(os.path.join(eps_dir, f))
            rows.append({"eps": os.path.basename(eps_dir), "cluster_counts": counts})
        out = os.path.join(sample_dir, f"{sample}_member_count.csv")
        pd.DataFrame(rows).sort_values("eps").to_csv(out, index=False)
        print(f"saved {out}")


if __name__ == "__main__":
    main()
