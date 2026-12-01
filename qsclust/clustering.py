"""Distance computation, DBSCAN epsilon sweeps and cluster scores."""

import numpy as np
from sklearn.cluster import DBSCAN
from sklearn.metrics import pairwise_distances, silhouette_score


def hamming_distance_matrix(binary_data):
    """Pairwise Hamming distance between rows of a 0/1 matrix."""
    return pairwise_distances(np.asarray(binary_data), metric="hamming")


def compute_db_di_score(data, labels):
    """Between/within cluster dispersion ratio Db/Di (ClusterV-style score).

    ``data`` is (n_samples, n_features); ``labels`` must not contain noise (-1).
    Returns ``inf`` when every cluster is perfectly homogeneous.
    """
    data = np.asarray(data, dtype=float)
    labels = np.asarray(labels)
    n = len(labels)
    grand_centroid = data.mean(axis=0)
    db = di = 0.0
    for lbl in np.unique(labels):
        points = data[labels == lbl]
        centroid = points.mean(axis=0)
        db += len(points) * np.sum((centroid - grand_centroid) ** 2)
        di += np.sum((points - centroid) ** 2)
    db /= n
    di /= n
    return np.inf if di == 0 else db / di


def dbscan_eps_sweep(distance_matrix, epsilons, min_samples=2, score="silhouette", binary_data=None):
    """Run DBSCAN for each epsilon and summarise the result.

    Parameters
    ----------
    score : {"silhouette", "dbdi", None}
        Quality score computed on non-noise points when there are >= 2 clusters.
        ``"dbdi"`` needs ``binary_data``.

    Yields
    ------
    (labels, summary) for every epsilon, where summary has keys
    eps, has_noise, noise_count, n_clusters, score.
    """
    if score == "dbdi" and binary_data is None:
        raise ValueError("score='dbdi' needs binary_data")
    for eps in epsilons:
        labels = DBSCAN(metric="precomputed", eps=eps, min_samples=min_samples).fit_predict(distance_matrix)
        mask = labels != -1
        filtered = labels[mask]
        n_clusters = len(np.unique(filtered))
        value = None
        if score and n_clusters >= 2:
            if score == "silhouette":
                value = silhouette_score(distance_matrix[mask][:, mask], filtered, metric="precomputed")
            elif score == "dbdi":
                value = compute_db_di_score(np.asarray(binary_data)[mask], filtered)
            else:
                raise ValueError(f"unknown score {score!r}")
        yield labels, {
            "eps": eps,
            "has_noise": bool((labels == -1).any()),
            "noise_count": int((labels == -1).sum()),
            "n_clusters": n_clusters,
            "score": value,
        }


def resolve_clusters(labels, distance_matrix, min_size=5, method="average", binary_data=None):
    """Merge small clusters and noise into their nearest cluster.

    1. While a cluster has fewer than ``min_size`` members, merge the smallest one
       into the nearest other cluster.
    2. Then assign every noise point (-1) to its nearest cluster.

    ``method="average"``: mean pairwise distance from ``distance_matrix``.
    ``method="centroid"``: Hamming distance between mean binary vectors (needs ``binary_data``).
    """
    labels = np.array(labels, copy=True)
    unique_labels = np.unique(labels)
    non_noise = [l for l in unique_labels if l != -1]
    has_noise = -1 in unique_labels

    if not non_noise:
        return labels
    if len(non_noise) == 1:
        if has_noise:
            labels[labels == -1] = non_noise[0]
        return labels

    def cluster_distance(c1, c2):
        idx1 = np.where(labels == c1)[0]
        idx2 = np.where(labels == c2)[0]
        if method == "average":
            return distance_matrix[np.ix_(idx1, idx2)].mean()
        if method == "centroid":
            return np.mean(binary_data[idx1].mean(axis=0) != binary_data[idx2].mean(axis=0))
        raise ValueError("method must be 'average' or 'centroid'")

    sizes = {l: np.sum(labels == l) for l in non_noise}
    small = [l for l, c in sizes.items() if c < min_size]
    if small:
        smallest = min(small, key=lambda l: sizes[l])
        dists = {other: cluster_distance(smallest, other) for other in non_noise if other != smallest}
        labels[labels == smallest] = min(dists, key=dists.get)
        return resolve_clusters(labels, distance_matrix, min_size, method, binary_data)

    if has_noise:
        current = [l for l in np.unique(labels) if l != -1]
        for idx in np.where(labels == -1)[0]:
            dists = {}
            for l in current:
                members = np.where(labels == l)[0]
                if method == "average":
                    dists[l] = distance_matrix[idx, members].mean()
                else:
                    dists[l] = np.mean(binary_data[idx] != binary_data[members].mean(axis=0))
            labels[idx] = min(dists, key=dists.get)
    return labels
