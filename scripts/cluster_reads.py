#!/usr/bin/env python
"""Cluster aligned sequences of one sample with DBSCAN over a range of epsilons.

Each sequence is turned into a binary vector of differences from a consensus
(G->A changes and gaps ignored), pairwise Hamming distances are computed, and
DBSCAN is run for every epsilon. For each epsilon the sequences of every
cluster are written to ``<outdir>/<eps>/cluster_<label>_<sample>.fasta``
(label -1 = noise).

Examples
--------
# first record of the alignment is the consensus (old job_XX.py scripts)
python scripts/cluster_reads.py -i sample.fasta -o result/sample --consensus first \
    --eps 0.004 0.005 0.006 0.007 0.008 0.009 0.01 0.02 0.03 0.04 0.05 0.06 --save-distance

# majority consensus, informative alleles only, silhouette plot (old clustering_clustercv.py)
python scripts/cluster_reads.py -i donor_aligned.fasta -o ClusterCV/donor \
    --features important --eps-range 0.01 0.4 0.01 --score silhouette --plot

# Db/Di score only, no FASTA output (old Clustering_Db_Di.py)
python scripts/cluster_reads.py -i donor_aligned.fasta -o dbdi/donor \
    --eps-range 0.0005 0.03 0.0005 --score dbdi --plot --no-write-clusters
"""

import argparse
import os

import numpy as np
import pandas as pd
from fastaio import consensus_sequence, read_fasta, separate_fasta

from qsclust import dbscan_eps_sweep, hamming_distance_matrix, important_features, mutation_vector
from qsclust.features import selected_feature_vector


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-i", "--input", required=True, help="aligned FASTA file (all sequences same length)")
    p.add_argument("-o", "--outdir", required=True, help="output folder for this sample")
    p.add_argument("--name", help="sample name used in output files (default: input file name)")
    p.add_argument("--consensus", choices=["first", "majority"], default="majority",
                   help="'first': first record is the consensus and is not clustered; "
                        "'majority': compute a majority consensus (default)")
    p.add_argument("--consensus-threshold", type=float, default=0.6,
                   help="minimum frequency for the majority consensus (default 0.6)")
    p.add_argument("--features", choices=["all", "important"], default="all",
                   help="'all': every non-G->A difference; 'important': only alleles with "
                        "frequency >= --min-allele-freq (default all)")
    p.add_argument("--min-allele-freq", type=float, default=15,
                   help="percent frequency for --features important (default 15)")
    eps = p.add_mutually_exclusive_group(required=True)
    eps.add_argument("--eps", type=float, nargs="+", help="explicit epsilon values")
    eps.add_argument("--eps-range", type=float, nargs=3, metavar=("START", "STOP", "STEP"),
                     help="epsilons from START up to (not including) STOP")
    p.add_argument("--min-samples", type=int, default=2, help="DBSCAN min_samples (default 2)")
    p.add_argument("--score", choices=["silhouette", "dbdi", "none"], default="none",
                   help="cluster quality score per epsilon (default none)")
    p.add_argument("--plot", action="store_true", help="save a plot of score and cluster count vs epsilon")
    p.add_argument("--save-distance", action="store_true", help="save the distance matrix as CSV")
    p.add_argument("--no-write-clusters", action="store_true", help="do not write cluster FASTA files")
    return p.parse_args(argv)


def epsilon_list(args):
    if args.eps:
        return args.eps
    start, stop, step = args.eps_range
    return np.round(np.arange(start, stop, step), 4).tolist()


def main(argv=None):
    args = parse_args(argv)
    name = args.name or os.path.splitext(os.path.basename(args.input))[0]
    os.makedirs(args.outdir, exist_ok=True)

    headers, seqs = read_fasta(args.input, seq_type="DNA", is_alignment=True)
    if args.consensus == "first":
        consensus, headers, seqs = seqs[0], headers[1:], seqs[1:]
    else:
        # keep_gaps=True so the consensus stays position-matched to the alignment
        consensus = consensus_sequence(seqs, args.consensus_threshold, keep_gaps=True)

    if args.features == "important":
        features = important_features(consensus, seqs, args.min_allele_freq)
        binary = np.array([selected_feature_vector(consensus, s, features) for s in seqs])
    else:
        binary = np.array([mutation_vector(consensus, s) for s in seqs])

    distance = hamming_distance_matrix(binary)
    print(f"{name}: distance matrix computed for {len(seqs)} sequences")
    if args.save_distance:
        pd.DataFrame(distance, index=headers, columns=headers).to_csv(
            os.path.join(args.outdir, f"{name}_distance.csv"))

    score = None if args.score == "none" else args.score
    results = []
    for labels, summary in dbscan_eps_sweep(distance, epsilon_list(args), args.min_samples, score, binary):
        results.append(summary)
        if score == "dbdi" and summary["score"] is not None and summary["n_clusters"] * 0.7 < summary["score"]:
            print(f"{name}: eps {summary['eps']} gives {summary['n_clusters']} clusters with Db/Di above 0.7 x clusters")
        if not args.no_write_clusters:
            separate_fasta(labels, headers, seqs, os.path.join(args.outdir, str(summary["eps"])), f"{name}.fasta")

    pd.DataFrame(results).to_csv(os.path.join(args.outdir, f"{name}_eps_summary.csv"), index=False)

    if args.plot and score:
        from qsclust.plotting import plot_dbdi_sweep, plot_eps_sweep
        out = os.path.join(args.outdir, f"{name}_{score}.png")
        if score == "dbdi":
            plot_dbdi_sweep(results, name, out)
        else:
            plot_eps_sweep(results, name, out)
    print(f"{name}: done, results in {args.outdir}")


if __name__ == "__main__":
    main()
