"""Smoke tests: every script runs end to end on a tiny synthetic alignment."""

import os
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest
from fastaio import read_fasta

from qsclust import compute_db_di_score, mutation_vector, remove_gap_file, resolve_clusters

HERE = os.path.dirname(__file__)
ROOT = os.path.dirname(HERE)
TOY = os.path.join(HERE, "data", "toy_aligned.fasta")


def run(script, *args):
    subprocess.run([sys.executable, os.path.join(ROOT, "scripts", script), *map(str, args)], check=True)


def test_mutation_vector_ignores_ga_and_gaps():
    assert mutation_vector("GAC-T", "AAG-A") == [0, 0, 1, 0, 1]


def test_remove_gap_file():
    assert remove_gap_file(["A--T", "A--T", "AC-T"], 0.5) == ["AT", "AT", "AT"]


def test_db_di_and_resolve():
    data = np.array([[0, 0], [0, 0], [1, 1], [1, 1]])
    assert compute_db_di_score(data, np.array([0, 0, 1, 1])) == np.inf
    d = np.array([[0, .1, .9, .9], [.1, 0, .9, .9], [.9, .9, 0, .1], [.9, .9, .1, 0]])
    assert list(resolve_clusters(np.array([0, 0, 1, -1]), d, min_size=1)) == [0, 0, 1, 1]


def test_cluster_reads_first_consensus(tmp_path):
    run("cluster_reads.py", "-i", TOY, "-o", tmp_path / "s", "--consensus", "first",
        "--eps", "0.02", "0.05", "--save-distance")
    files = sorted(os.listdir(tmp_path / "s" / "0.05"))
    assert "cluster_0_toy_aligned.fasta" in files and "cluster_1_toy_aligned.fasta" in files
    assert os.path.exists(tmp_path / "s" / "toy_aligned_distance.csv")


@pytest.mark.parametrize("score", ["silhouette", "dbdi"])
def test_cluster_reads_scores_and_plot(tmp_path, score):
    run("cluster_reads.py", "-i", TOY, "-o", tmp_path, "--name", "toy", "--features", "important",
        "--eps-range", "0.05", "0.6", "0.1", "--score", score, "--plot")
    summary = pd.read_csv(tmp_path / "toy_eps_summary.csv")
    assert summary["n_clusters"].max() >= 2
    assert os.path.exists(tmp_path / f"toy_{score}.png")


def test_downstream_pipeline(tmp_path):
    run("cluster_reads.py", "-i", TOY, "-o", tmp_path / "res" / "toy", "--consensus", "first", "--eps", "0.05")
    run("count_cluster_members.py", tmp_path / "res")
    run("remove_gap_columns.py", tmp_path / "res", tmp_path / "gap", "--min-seqs", "2")
    assert os.listdir(tmp_path / "gap" / "toy" / "0.05")
    run("mutations_per_eps.py", tmp_path / "res", "--exclude-noise", "--workers", "1")
    assert os.path.exists(tmp_path / "res" / "toy" / "toy_mut_eps.png")
    run("merge_small_clusters.py", "-i", TOY, "-o", tmp_path / "chosen", "--eps", "0.3", "--min-size", "3")
    labels = pd.read_csv(tmp_path / "chosen" / "labels.csv")
    assert (labels["after merge"] != -1).all()


def test_positions_hotspots_and_tables(tmp_path):
    run("mutation_positions.py", "-i", TOY, "-o", tmp_path, "-p", "toy")
    assert sum(1 for _ in open(tmp_path / "toy_list3.txt")) == 18
    ids = tmp_path / "hyp.txt"
    ids.write_text("groupA_0\ngroupA_1\n")
    run("hotspot_positions.py", "-i", TOY, "--hypermutated", ids, "-o", tmp_path)
    assert os.path.exists(tmp_path / "pos_freq_hyp.csv")

    pd.DataFrame({"AAA_AGA": [2.0]}, index=["s1"]).to_csv(tmp_path / "m.csv")
    pd.DataFrame({"AAA": [4.0]}, index=["s1"]).to_csv(tmp_path / "t.csv")
    run("normalize_counts.py", tmp_path / "m.csv", tmp_path / "t.csv", "-o", tmp_path / "n.csv")
    assert pd.read_csv(tmp_path / "n.csv", index_col=0).iloc[0, 0] == 0.5
    run("merge_csv.py", str(tmp_path / "[mt].csv"), "-o", tmp_path / "all.csv")


def test_split_by_group(tmp_path):
    headers, _ = read_fasta(TOY)
    meta = pd.DataFrame({"Sample": headers[1:], "Donor": ["A" if h.startswith("groupA") else "B" for h in headers[1:]]})
    meta.to_csv(tmp_path / "meta.csv", index=False)
    run("split_by_group.py", TOY, tmp_path / "meta.csv", "-o", tmp_path / "by")
    assert sorted(os.listdir(tmp_path / "by")) == ["A.fasta", "B.fasta"]


def test_hypermut_similarity(tmp_path):
    headers, seqs = read_fasta(TOY)
    summary = pd.DataFrame({"fisher_p": [0.01, 0.01, 0.5], "Donor": ["D1"] * 3, "tissue": ["blood", "gut", "gut"]},
                           index=headers[1:4])
    summary.to_csv(tmp_path / "summary.csv")
    os.makedirs(tmp_path / "clusters" / "D1")
    with open(tmp_path / "clusters" / "D1" / "cluster_0.fasta", "w") as fh:
        fh.writelines(f">{h}\n{s}\n" for h, s in zip(headers[1:6], seqs[1:6]))
    run("hypermut_similarity.py", "--summary", tmp_path / "summary.csv", "--fasta", TOY,
        "--clusters", tmp_path / "clusters", "-o", tmp_path / "sim", "--workers", "1")
    assert len(pd.read_csv(tmp_path / "sim" / "hypermut_vs_all_similarity.csv")) == 10
