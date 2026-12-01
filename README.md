# HIV/SIV quasispecies clustering

Cluster aligned HIV/SIV sequences (single-genome sequences or long reads) from
one sample into quasispecies with DBSCAN, choose the clustering resolution
(epsilon), and analyse mutations inside the final clusters.

Each sequence is converted into a binary vector of differences from a consensus.
G→A changes are ignored so that APOBEC3 hypermutation does not drive the
clustering. Distances are Hamming distances between these vectors.

## Install

```bash
git clone https://github.com/nrhaghjoo/hiv-quasispecies-clustering.git
cd hiv-quasispecies-clustering
pip install -e ".[scripts]"
```

This also installs [fastaio](https://github.com/nrhaghjoo/fastaio) for FASTA reading and writing.

## Workflow

```text
all sequences ──split_by_group──▶ one FASTA per donor ──MAFFT──▶ aligned FASTA
      │
      ▼
cluster_reads.py ──▶ <eps>/cluster_<label>_<sample>.fasta + eps summary/plot
      │
      ├─ count_cluster_members.py   cluster sizes per epsilon
      ├─ mutations_per_eps.py       total mutations per epsilon (helps choose eps)
      ├─ combine_eps_plots.py       one PDF page per sample with both plots
      ▼
merge_small_clusters.py (chosen eps) ──▶ final clusters + labels.csv
      │
      ├─ remove_gap_columns.py      drop gap-rich columns, add consensus
      ├─ mutation_positions.py      mutation lists (1, 3, 5-nt context)
      ├─ hotspot_positions.py       G→A hotspots, hypermutated vs others
      └─ hypermut_similarity.py     similarity to hypermutated sequences
```

## Scripts

Every script has `--help`. The main ones:

```bash
# epsilon sweep, first record of the alignment is the consensus
python scripts/cluster_reads.py -i sample_aligned.fasta -o result/sample \
    --consensus first --eps 0.004 0.005 0.01 0.02 0.05 --save-distance

# majority consensus + informative alleles + silhouette plot
python scripts/cluster_reads.py -i donor_aligned.fasta -o ClusterCV/donor \
    --features important --eps-range 0.01 0.4 0.01 --score silhouette --plot

# final clusters at a chosen epsilon (or --eps-table with columns sample,eps)
python scripts/merge_small_clusters.py -i donor_aligned.fasta -o chosen_clusters/donor --eps 0.09
```

| Script | Purpose |
|---|---|
| `cluster_reads.py` | DBSCAN over a range of epsilons; silhouette or Db/Di (ClusterV-style) score |
| `merge_small_clusters.py` | final clustering; merge clusters smaller than `--min-size` and noise into the nearest cluster |
| `count_cluster_members.py` | number of sequences per cluster for every epsilon |
| `mutations_per_eps.py` | trinucleotide-context mutation totals per epsilon |
| `combine_eps_plots.py` | stack score and mutation plots into one PDF |
| `remove_gap_columns.py` | remove columns with > 90 % gaps and prepend a consensus |
| `mutation_positions.py` | per-sequence mutation positions and 1/3/5-nt context changes |
| `hotspot_positions.py` | G→A (GG/GA context) positions in hypermutated vs other sequences |
| `hypermut_similarity.py` | similarity between hypermutated sequences and to all sequences after masking APOBEC sites |
| `split_by_group.py` | split a FASTA by a metadata column (e.g. donor), optionally adding a consensus |
| `normalize_counts.py` | divide context-mutation counts by reference-triplet counts |
| `merge_csv.py` | stack many CSV files into one |

## Running on a cluster (SLURM)

Run one array job instead of one job script per sample:

```bash
ls data/*_aligned.fasta > samples.txt
mkdir -p logs
sbatch --array=1-$(wc -l < samples.txt) slurm/cluster_reads_array.sbatch samples.txt result/
```

## Python API

```python
from fastaio import read_fasta
from qsclust import mutation_vector, hamming_distance_matrix, dbscan_eps_sweep

headers, seqs = read_fasta("sample_aligned.fasta", is_alignment=True)
binary = [mutation_vector(seqs[0], s) for s in seqs[1:]]
dist = hamming_distance_matrix(binary)
for labels, summary in dbscan_eps_sweep(dist, [0.01, 0.02], score="silhouette"):
    print(summary)
```

## Tests

```bash
pip install -e ".[scripts,test]"
pytest
```
