#!/usr/bin/env python
"""Remove gap-dominated columns from cluster FASTA files and add a consensus.

Walks ``<input_dir>/<sample>/<eps>/cluster_*.fasta`` (the layout written by
cluster_reads.py), skips noise clusters (-1) and clusters with fewer than
``--min-seqs`` sequences, removes columns with more than ``--gap-threshold``
gaps and writes the result with a ``consensus`` record first to
``<output_dir>/<sample>/<eps>/cluster_<n>_gapremv_<threshold>.fasta``.

Example
-------
python scripts/remove_gap_columns.py result/ result_gap_removed/
"""

import argparse
import os
import re

from fastaio import consensus_sequence_with_dashes, read_fasta, save_2_fasta

from qsclust import remove_gap_file


def subdirs(path):
    return sorted(d for d in os.listdir(path) if os.path.isdir(os.path.join(path, d)))


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("input_dir")
    p.add_argument("output_dir")
    p.add_argument("--gap-threshold", type=float, default=0.90)
    p.add_argument("--consensus-threshold", type=float, default=0.6)
    p.add_argument("--min-seqs", type=int, default=10)
    args = p.parse_args(argv)

    for sample in subdirs(args.input_dir):
        for eps in subdirs(os.path.join(args.input_dir, sample)):
            src = os.path.join(args.input_dir, sample, eps)
            dst = os.path.join(args.output_dir, sample, eps)
            os.makedirs(dst, exist_ok=True)
            for file in sorted(os.listdir(src)):
                if not os.path.isfile(os.path.join(src, file)) or file.startswith("cluster_-1"):
                    continue
                cluster = re.search(r"\d{1,5}", file).group()
                headers, msa = read_fasta(os.path.join(src, file))
                if len(headers) < args.min_seqs:
                    continue
                msa = remove_gap_file(msa, args.gap_threshold)
                consensus = consensus_sequence_with_dashes(msa, args.consensus_threshold)
                save_2_fasta(["consensus"] + headers, [consensus] + msa,
                             os.path.join(dst, f"cluster_{cluster}_gapremv_{args.gap_threshold}.fasta"))


if __name__ == "__main__":
    main()
