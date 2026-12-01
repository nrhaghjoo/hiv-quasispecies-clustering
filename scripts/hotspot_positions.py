#!/usr/bin/env python
"""Count APOBEC3G-context G->A positions (GG or GA) in hypermutated vs other sequences.

Sequences listed in ``--hypermutated`` (one ID per line) are counted separately.
Writes ``pos_freq_hyp.csv`` and ``pos_freq_non_hyp.csv`` (0-based alignment
position, number of sequences mutated there).

Example
-------
python scripts/hotspot_positions.py -i cluster_1.fasta --hypermutated hyp_ids.txt -o hotspots/
"""

import argparse
import os
from collections import Counter

import pandas as pd
from fastaio import consensus_sequence_with_dashes, read_fasta


def find_ga_points(consensus, query):
    """Positions where consensus G became A and the next query base is G or A."""
    return [i for i in range(len(consensus) - 1)
            if consensus[i] == "G" and query[i] == "A" and query[i + 1] in "GA"]


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-i", "--input", required=True, help="aligned FASTA file")
    p.add_argument("--hypermutated", required=True, help="text file with one hypermutated sequence ID per line")
    p.add_argument("-o", "--output-folder", required=True)
    p.add_argument("--consensus-threshold", type=float, default=0.6)
    args = p.parse_args(argv)

    with open(args.hypermutated) as fh:
        hyp = {line.strip() for line in fh if line.strip()}
    os.makedirs(args.output_folder, exist_ok=True)
    headers, msa = read_fasta(args.input, is_alignment=True)
    consensus = consensus_sequence_with_dashes(msa, args.consensus_threshold)

    hyp_pos, other_pos = Counter(), Counter()
    for header, seq in zip(headers, msa):
        (hyp_pos if header in hyp else other_pos).update(find_ga_points(consensus, seq))
    for counter, name in ((hyp_pos, "pos_freq_hyp.csv"), (other_pos, "pos_freq_non_hyp.csv")):
        pd.DataFrame(counter.items(), columns=["number", "count"]).to_csv(
            os.path.join(args.output_folder, name), index=False)
    print("Process completed successfully.")


if __name__ == "__main__":
    main()
