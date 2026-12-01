"""Remove gap-dominated columns from an alignment."""

from collections import Counter


def get_gap_position(msa, threshold):
    """Indices of columns whose fraction of ``-`` is greater than ``threshold``."""
    n = len(msa)
    return [col for col, column in enumerate(zip(*msa)) if Counter(column)["-"] / n > threshold]


def remove_position(seq, pos):
    """Return ``seq`` without the positions in ``pos``."""
    pos = set(pos)
    return "".join(ch for i, ch in enumerate(seq) if i not in pos)


def remove_gap_file(msa, threshold):
    """Drop every column with more than ``threshold`` gaps from all sequences."""
    pos = set(get_gap_position(msa, threshold))
    return [remove_position(seq, pos) for seq in msa]
