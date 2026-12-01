"""Plots for epsilon sweeps."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402


def plot_eps_sweep(results, title, save_path, score_label="Silhouette Score"):
    """Two panels: score vs epsilon, and number of clusters vs epsilon
    (yellow points = noise present)."""
    eps = [r["eps"] for r in results]
    scores = [r["score"] for r in results]
    counts = [r["n_clusters"] for r in results]
    colors = ["yellow" if r["has_noise"] else "blue" for r in results]

    fig, axes = plt.subplots(2, 1, figsize=(10, 10), sharex=True)
    fig.suptitle(title, fontsize=16, fontweight="bold")
    axes[0].plot(eps, scores, marker="o", color="green")
    axes[0].set_ylabel(score_label)
    axes[0].set_title(f"{score_label} vs Epsilon")
    axes[1].plot(eps, counts, color="gray", linewidth=1.5)
    axes[1].scatter(eps, counts, c=colors, s=80, edgecolor="black")
    axes[1].set_ylabel("Number of Clusters")
    axes[1].set_xlabel("Epsilon")
    axes[1].set_title("Cluster Count vs Epsilon (Yellow = Noise Present)")
    for e in eps:
        for ax in axes:
            ax.axvline(x=e, color="lightgray", linestyle="--", linewidth=0.6)
    plt.xticks(eps, rotation=90)
    plt.tight_layout(rect=[0, 0, 1, 0.96])
    plt.savefig(save_path, dpi=300)
    plt.close(fig)


def plot_dbdi_sweep(results, title, save_path, factor=0.7):
    """Db/Di score and (number of clusters x factor) on one axis."""
    eps = [r["eps"] for r in results]
    scores = [r["score"] for r in results]
    line = [r["n_clusters"] * factor for r in results]
    colors = ["yellow" if r["has_noise"] else "blue" for r in results]

    fig, ax = plt.subplots(figsize=(10, 6))
    fig.suptitle(title, fontsize=16, fontweight="bold")
    ax.plot(eps, scores, marker="o", color="green", label="Db/Di score")
    ax.plot(eps, line, color="gray", linewidth=1.5, label=f"Cluster count x {factor}")
    ax.scatter(eps, line, c=colors, s=10, edgecolor="black", zorder=5)
    ax.set_xlabel("Epsilon")
    ax.set_ylabel("Value")
    ax.set_title(f"Db/Di score & cluster count x {factor} vs Epsilon (Yellow = Noise Present)")
    for e in eps:
        ax.axvline(x=e, color="lightgray", linestyle="--", linewidth=0.6)
    plt.xticks(eps, rotation=90)
    ax.legend(loc="upper right")
    plt.tight_layout(rect=[0, 0, 1, 0.96])
    plt.savefig(save_path, dpi=300)
    plt.close(fig)
