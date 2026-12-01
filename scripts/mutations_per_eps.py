#!/usr/bin/env python
"""Total trinucleotide-context mutations per epsilon, to help choose epsilon.

For every cluster FASTA in ``<root>/<sample>/<eps>/`` each sequence is
re-aligned (global, Biopython) to the cluster consensus and mutations whose
3-nt window has no gap are counted. The per-epsilon totals are plotted to
``<root>/<sample>/<sample>_mut_eps.png``.

Example
-------
python scripts/mutations_per_eps.py ClusterCV/ --exclude-noise
"""

import argparse
import os
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import partial

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
from Bio.Align import PairwiseAligner  # noqa: E402
from fastaio import consensus_sequence, read_fasta  # noqa: E402


def find_mutations(seq1, seq2):
    """Positions (not first/last) where two aligned sequences differ."""
    return [i for i in range(len(seq1)) if seq1[i] != seq2[i] and 1 <= i < len(seq1) - 1]


def cluster_mutation_count(fasta_path, consensus_threshold=0.6):
    viruses, msa = read_fasta(fasta_path, is_alignment=True)
    consensus = consensus_sequence(msa, consensus_threshold)
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -5
    aligner.extend_gap_score = -1
    counts = defaultdict(lambda: defaultdict(int))
    for name, seq in zip(viruses, msa):
        best = aligner.align(consensus, seq.replace("-", ""))[0]
        a1, a2 = best[0], best[1]
        for m in find_mutations(a1, a2):
            if "-" not in a1[m - 1:m + 2] and "-" not in a2[m - 1:m + 2]:
                counts[name][a1[m - 1:m + 2] + "_" + a2[m - 1:m + 2]] += 1
    return pd.DataFrame.from_dict(counts, orient="index").fillna(0).sum().sum()


def count_mutations_in_eps(eps_folder, with_noise=True):
    files = [
        os.path.join(eps_folder, f) for f in os.listdir(eps_folder)
        if os.path.isfile(os.path.join(eps_folder, f)) and os.path.getsize(os.path.join(eps_folder, f))
        and (with_noise or not f.startswith("cluster_-1"))
    ]
    return os.path.basename(eps_folder), sum(cluster_mutation_count(f) for f in files)


def subfolders(root):
    return sorted(os.path.join(root, f) for f in os.listdir(root) if os.path.isdir(os.path.join(root, f)))


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("root", help="folder with one sub-folder per sample")
    p.add_argument("--exclude-noise", action="store_true", help="skip cluster -1")
    p.add_argument("--workers", type=int, default=None)
    args = p.parse_args(argv)

    for sample_dir in subfolders(args.root):
        sample = os.path.basename(sample_dir)
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            results = list(ex.map(partial(count_mutations_in_eps, with_noise=not args.exclude_noise),
                                  subfolders(sample_dir)))
        df = pd.DataFrame(results, columns=["eps", "mutation_count"]).sort_values("eps")
        df.to_csv(os.path.join(sample_dir, f"{sample}_mut_eps.csv"), index=False)
        plt.figure(figsize=(10, 5))
        plt.plot(df["eps"], df["mutation_count"], marker="o")
        for x in df["eps"]:
            plt.axvline(x=x, color="gray", linestyle="--", alpha=0.3)
        plt.xlabel("EPS")
        plt.ylabel("Mutation Count")
        plt.title(f"Mutation Count per EPS for {sample}")
        plt.xticks(rotation=90)
        plt.tight_layout()
        out = os.path.join(sample_dir, f"{sample}_mut_eps.png")
        plt.savefig(out, dpi=300)
        plt.close()
        print(f"Plot saved to: {out}")


if __name__ == "__main__":
    main()
