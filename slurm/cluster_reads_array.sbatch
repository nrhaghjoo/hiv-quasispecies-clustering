#!/bin/bash
# Run cluster_reads.py for many samples as one SLURM job array.
#
# 1. Put one aligned FASTA path per line in samples.txt
# 2. Submit with one array task per line:
#      sbatch --array=1-$(wc -l < samples.txt) slurm/cluster_reads_array.sbatch samples.txt result/
#
#SBATCH --job-name=cluster_reads
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err

set -euo pipefail

SAMPLES=${1:?usage: sbatch --array=1-N cluster_reads_array.sbatch samples.txt OUTDIR}
OUTDIR=${2:?usage: sbatch --array=1-N cluster_reads_array.sbatch samples.txt OUTDIR}

# activate your environment here, e.g.
# source "$HOME/miniconda3/bin/activate" qsclust

INPUT=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$SAMPLES")
NAME=$(basename "$INPUT" .fasta)

python scripts/cluster_reads.py \
    --input "$INPUT" \
    --outdir "$OUTDIR/$NAME" \
    --consensus first \
    --eps 0.004 0.005 0.006 0.007 0.008 0.009 0.01 0.02 0.03 0.04 0.05 0.06 \
    --save-distance
