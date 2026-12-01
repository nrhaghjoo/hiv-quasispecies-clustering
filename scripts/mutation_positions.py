#!/usr/bin/env python
"""List every mutation of each sequence relative to the alignment consensus.

Writes five text files with prefix ``<prefix>_``:
  pos.txt     1-based mutated positions
  list1.txt   single-nucleotide changes   (e.g. G_A)
  list3.txt   3-nt context changes        (e.g. TGG_TAG)
  list5.txt   5-nt context changes
  length.txt  [non-gap length, (first, last) non-gap position]

Example
-------
python scripts/mutation_positions.py -i cluster_1.fasta -o positions/ --prefix donor_c1
"""

import argparse
import os
import re

from fastaio import consensus_sequence_with_dashes, read_fasta


def find_mutation_points(seq1, seq2):
    return [i for i in range(len(seq1)) if seq1[i] != seq2[i]]


def start_end(seq):
    matches = list(re.finditer(r"[TCGA]", seq))
    if not matches:
        return None, None
    return matches[0].start() + 1, matches[-1].start() + 1


def seq_size(seq):
    return len(re.sub(r"[^TCGA]", "", seq))


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-i", "--input", required=True, help="aligned FASTA file")
    p.add_argument("-o", "--output-folder", required=True)
    p.add_argument("-p", "--prefix", required=True, help="prefix for output files")
    p.add_argument("--consensus-threshold", type=float, default=0.6)
    args = p.parse_args(argv)

    os.makedirs(args.output_folder, exist_ok=True)
    headers, msa = read_fasta(args.input, is_alignment=True)
    consensus = consensus_sequence_with_dashes(msa, args.consensus_threshold)
    seq_length = len(msa[0])
    out = {k: open(os.path.join(args.output_folder, f"{args.prefix}_{k}.txt"), "w")
           for k in ("pos", "list1", "list3", "list5", "length")}
    try:
        for header, seq in zip(headers, msa):
            points = find_mutation_points(consensus, seq)
            list_1, list_3, list_5 = [], [], []
            for m in points:
                list_1.append(f"{consensus[m]}_{seq[m]}")
                if 1 <= m <= seq_length - 1:
                    list_3.append(f"{consensus[m - 1:m + 2]}_{seq[m - 1:m + 2]}")
                if 2 <= m <= seq_length - 2:
                    list_5.append(f"{consensus[m - 2:m + 3]}_{seq[m - 2:m + 3]}")
            out["pos"].write(f"{header} : {[m + 1 for m in points]}\n")
            out["list1"].write(f"{header} : {list_1}\n")
            out["list3"].write(f"{header} : {list_3}\n")
            out["list5"].write(f"{header} : {list_5}\n")
            out["length"].write(f"{header} : {[seq_size(seq), start_end(seq)]}\n")
    finally:
        for fh in out.values():
            fh.close()
    print("Process completed successfully.")


if __name__ == "__main__":
    main()
