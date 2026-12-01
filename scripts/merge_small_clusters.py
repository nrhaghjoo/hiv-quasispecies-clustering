#!/usr/bin/env python
"""Final clustering of one sample at a chosen epsilon, then merge small clusters
and noise into their nearest cluster.

Writes ``<outdir>/labels.csv`` (labels before and after merging) and one FASTA
per final cluster.

Example
-------
python scripts/merge_small_clusters.py -i donor_aligned.fasta -o chosen_clusters/donor --eps 0.09

# or look up the epsilon of each sample in a table with columns: sample,eps
python scripts/merge_small_clusters.py -i donor_aligned.fasta -o chosen_clusters/donor \
    --eps-table chosen_eps.csv --name donor
"""

import argparse
import os

import numpy as np
import pandas as pd
from fastaio import consensus_sequence, read_fasta, separate_fasta
from sklearn.cluster import DBSCAN

from qsclust import hamming_distance_matrix, important_features, resolve_clusters
from qsclust.features import selected_feature_vector


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-i", "--input", required=True, help="aligned FASTA file")
    p.add_argument("-o", "--outdir", required=True)
    p.add_argument("--name", help="sample name (default: input file name)")
    eps = p.add_mutually_exclusive_group(required=True)
    eps.add_argument("--eps", type=float, help="DBSCAN epsilon")
    eps.add_argument("--eps-table", help="CSV with columns sample,eps")
    p.add_argument("--min-size", type=int, default=5, help="minimum cluster size (default 5)")
    p.add_argument("--method", choices=["average", "centroid"], default="average")
    p.add_argument("--consensus-threshold", type=float, default=0.6)
    p.add_argument("--min-allele-freq", type=float, default=15)
    return p.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    name = args.name or os.path.splitext(os.path.basename(args.input))[0]
    if args.eps_table:
        table = pd.read_csv(args.eps_table).set_index("sample")["eps"]
        eps = float(table[name])
    else:
        eps = args.eps

    headers, seqs = read_fasta(args.input, is_alignment=True)
    consensus = consensus_sequence(seqs, args.consensus_threshold, keep_gaps=True)
    features = important_features(consensus, seqs, args.min_allele_freq)
    binary = np.array([selected_feature_vector(consensus, s, features) for s in seqs])
    distance = hamming_distance_matrix(binary)

    labels = DBSCAN(metric="precomputed", eps=eps, min_samples=2).fit_predict(distance)
    final = resolve_clusters(labels, distance, min_size=args.min_size, method=args.method, binary_data=binary)

    os.makedirs(args.outdir, exist_ok=True)
    pd.DataFrame({"header": headers, "before merge": labels, "after merge": final}).to_csv(
        os.path.join(args.outdir, "labels.csv"), index=False)
    separate_fasta(final, headers, seqs, args.outdir, f"{name}.fasta")
    print(f"{name}: eps={eps}, {len(set(final))} final clusters -> {args.outdir}")


if __name__ == "__main__":
    main()
