#!/usr/bin/env python
"""Split one FASTA file into one file per group (e.g. per donor) using a metadata table.

The metadata (CSV or Excel) must have a column with the sequence name
(``--id-column``, default ``Sample``) and a grouping column (``--group-column``,
default ``Donor``). Optionally add a majority consensus as the first record of
each output file, computed from a matching aligned file
``<aligned_dir>/<group>_aligned.fasta``.

Example
-------
python scripts/split_by_group.py all.fasta metadata.xlsx --sheet Database -o by_donor/
python scripts/split_by_group.py all.fasta metadata.xlsx -o by_donor_with_consensus/ \
    --add-consensus-from by_donor_aligned/
"""

import argparse
import os

import pandas as pd
from fastaio import consensus_sequence, read_fasta, save_2_fasta


def read_table(path, sheet=None):
    if path.endswith((".xlsx", ".xls")):
        return pd.read_excel(path, sheet_name=sheet or 0)
    return pd.read_csv(path)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("fasta")
    p.add_argument("metadata", help="CSV or Excel file")
    p.add_argument("-o", "--outdir", required=True)
    p.add_argument("--sheet", help="Excel sheet name")
    p.add_argument("--id-column", default="Sample")
    p.add_argument("--group-column", default="Donor")
    p.add_argument("--add-consensus-from", metavar="ALIGNED_DIR",
                   help="prepend the consensus of <ALIGNED_DIR>/<group>_aligned.fasta")
    p.add_argument("--consensus-threshold", type=float, default=0.6)
    args = p.parse_args(argv)

    meta = read_table(args.metadata, args.sheet)
    headers, seqs = read_fasta(args.fasta)
    data = pd.merge(meta, pd.DataFrame({"header": headers, "sequence": seqs}),
                    left_on=args.id_column, right_on="header")
    os.makedirs(args.outdir, exist_ok=True)
    for group, sub in data.groupby(args.group_column):
        names, sequences = sub[args.id_column].tolist(), sub["sequence"].tolist()
        if args.add_consensus_from:
            _, msa = read_fasta(os.path.join(args.add_consensus_from, f"{group}_aligned.fasta"), is_alignment=True)
            names = ["consensus"] + names
            sequences = [consensus_sequence(msa, args.consensus_threshold)] + sequences
        save_2_fasta(names, sequences, os.path.join(args.outdir, f"{group}.fasta"))


if __name__ == "__main__":
    main()
