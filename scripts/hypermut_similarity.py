#!/usr/bin/env python
"""Similarity between hypermutated sequences, and between every sequence and the
hypermutated sequences of the same donor after masking APOBEC sites.

Inputs
------
--summary   Hypermut summary CSV; first column = sequence name, plus columns
            ``fisher_p``, ``Donor`` and ``tissue``.
--fasta     FASTA with all sequences.
--clusters  folder with ``<donor>/*.fasta`` cluster alignments.

Only donors whose hypermutated sequences come from more than one tissue are used.

Outputs (in --outdir)
---------------------
hypermut_pairwise_similarity.csv   hypermutated vs hypermutated (same donor)
hypermut_vs_all_similarity.csv     every masked sequence vs the donor's hypermutated ones

Example
-------
python scripts/hypermut_similarity.py --summary ALL_summary.csv --fasta all.fasta \
    --clusters chosen_clusters/ -o similarity/
"""

import argparse
import glob
import os
from functools import partial
from multiprocessing import Pool

import pandas as pd
from Bio import pairwise2
from fastaio import consensus_sequence, read_fasta


def trim_gaps(seq):
    return seq.strip("-")


def pairwise_similarity(seq1, seq2):
    """Global alignment score (matches) divided by the shorter aligned length."""
    aligned1, aligned2, score, _, _ = pairwise2.align.globalxx(seq1, seq2)[0]
    return score / min(len(trim_gaps(aligned1)), len(trim_gaps(aligned2)))


def find_apobec_positions(msa, ref):
    """Alignment columns where the reference has GG/GA and some sequence has A."""
    return [i for i, column in enumerate(zip(*msa))
            if i <= len(ref) - 2 and ref[i] == "G" and ref[i + 1] in "GA" and "A" in column]


def revert_mutation(msa, positions):
    """Put G back at the given positions wherever a sequence has A."""
    positions = set(positions)
    return ["".join("G" if i in positions and c == "A" else c for i, c in enumerate(seq)) for seq in msa]


def delete_gap(msa):
    return [seq.replace("-", "") for seq in msa]


def slice_hypermutated(hyp, headers, seqs, donor):
    names = set(hyp[hyp["Donor"] == donor].index)
    keep = [i for i, h in enumerate(headers) if h in names]
    return [headers[i] for i in keep], [seqs[i] for i in keep]


def _pairs_from(i, headers, seqs):
    return {(headers[i], headers[j]): pairwise_similarity(seqs[i], seqs[j]) for j in range(i + 1, len(seqs))}


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--summary", required=True)
    p.add_argument("--fasta", required=True)
    p.add_argument("--clusters", required=True)
    p.add_argument("-o", "--outdir", required=True)
    p.add_argument("--pvalue", type=float, default=0.05, help="Fisher p-value cut-off for hypermutation")
    p.add_argument("--consensus-threshold", type=float, default=0.6)
    p.add_argument("--workers", type=int, default=None)
    args = p.parse_args(argv)
    os.makedirs(args.outdir, exist_ok=True)

    summary = pd.read_csv(args.summary, index_col=0)
    hyp = summary[summary["fisher_p"] <= args.pvalue]
    all_headers, all_seqs = read_fasta(args.fasta)
    donors = [d for d in summary["Donor"].unique() if hyp[hyp["Donor"] == d]["tissue"].nunique() > 1]

    # 1. hypermutated vs hypermutated within each donor
    rows = []
    with Pool(args.workers) as pool:
        for donor in donors:
            headers, seqs = slice_hypermutated(hyp, all_headers, all_seqs, donor)
            for res in pool.map(partial(_pairs_from, headers=headers, seqs=seqs), range(len(seqs))):
                rows += [(h1, h2, sim) for (h1, h2), sim in res.items()]
    pd.DataFrame(rows, columns=["seq_name1", "seq_name2", "similarity"]).to_csv(
        os.path.join(args.outdir, "hypermut_pairwise_similarity.csv"), index=False)

    # 2. every sequence (APOBEC sites masked) vs the donor's hypermutated sequences
    frames = []
    with Pool(args.workers) as pool:
        for donor in donors:
            donor_headers, donor_seqs = [], []
            for path in sorted(glob.glob(os.path.join(args.clusters, str(donor), "*.fasta"))):
                headers, seqs = read_fasta(path, is_alignment=True)
                _, hyp_seqs = slice_hypermutated(hyp, headers, seqs, donor)
                ref = consensus_sequence(seqs, args.consensus_threshold, keep_gaps=True)
                masked = delete_gap(revert_mutation(seqs, find_apobec_positions(hyp_seqs, ref)))
                donor_headers += headers
                donor_seqs += masked
            hyp_headers, hyp_seqs = slice_hypermutated(hyp, donor_headers, donor_seqs, donor)
            for name, seq in zip(donor_headers, donor_seqs):
                sims = pool.map(partial(pairwise_similarity, seq), hyp_seqs)
                frames.append(pd.DataFrame({"donor": donor, "cluster_seq": name, "hyp_seq": hyp_headers, "sim": sims}))
    out = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=["donor", "cluster_seq", "hyp_seq", "sim"])
    out.to_csv(os.path.join(args.outdir, "hypermut_vs_all_similarity.csv"), index=False)


if __name__ == "__main__":
    main()
