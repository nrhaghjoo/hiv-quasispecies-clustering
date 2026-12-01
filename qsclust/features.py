"""Turn aligned sequences into binary feature vectors relative to a consensus."""

from collections import Counter, defaultdict


def mutation_vector(consensus, seq):
    """1 at every position where ``seq`` differs from ``consensus``, 0 elsewhere.

    Gaps in either sequence and G->A changes (APOBEC3 hypermutation) are ignored,
    so clustering is driven by non-APOBEC variation.
    """
    return [
        1 if c != "-" and s != "-" and c != s and (c != "G" or s != "A") else 0
        for c, s in zip(consensus, seq)
    ]


def important_features(consensus, msa, threshold):
    """Find informative alleles: ``{position: ["<consensus>_<allele>", ...]}``.

    An allele is kept when it differs from the consensus, is not a G->A change and
    its frequency (percent of all sequences, gaps included in the denominator) is
    >= ``threshold``.
    """
    alleles = defaultdict(list)
    for pos, column in enumerate(zip(*msa)):
        counter = Counter(column)
        seq_number = sum(counter.values())
        del counter["-"]
        snv_exists = len(counter) != 1
        cons = consensus[pos]
        if cons != "-" and snv_exists:
            for allele, count in counter.items():
                freq = round(count / seq_number, 4) * 100
                if cons != allele and freq >= threshold and not (cons == "G" and allele == "A"):
                    alleles[pos] = alleles[pos] + ["_".join([cons, allele])]
    return alleles


def selected_feature_vector(consensus, seq, features):
    """Binary vector over the alleles returned by :func:`important_features`."""
    return [
        1 if f"{consensus[pos]}_{seq[pos]}" == allele else 0
        for pos, alleles in features.items()
        for allele in alleles
    ]
