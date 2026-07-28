#!/bin/bash
#SBATCH --job-name=prepBulk
#SBATCH --output=logs/04_prepare_pseudobulk_mixtures_%A_%a.out
#SBATCH --array=1-10
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=512G

set -euo pipefail

# --------------------
# EDIT THESE PATHS
# --------------------
PROJECT="${PROJECT_ROOT:?Set PROJECT_ROOT before running this script}"
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
SPLIT_ROOT=${PROJECT}/data/lupus_splits
BIG_H5AD=${PROJECT}/data/lupus/lupus.h5ad
PY="${SCRIPT_DIR}/04_prepare_pseudobulk_mixtures.py"
LOGDIR=${PROJECT}/logs
# --------------------

mkdir -p "${LOGDIR}"

split_id=$(printf "split%02d" ${SLURM_ARRAY_TASK_ID})
split_dir=${SPLIT_ROOT}/${split_id}

echo "Split: ${split_id}"
echo "Split dir: ${split_dir}"
echo "Big h5ad: ${BIG_H5AD}"

# If you need an environment:
# source ~/.bashrc
# conda activate your_env

python "${PY}" \
  --split_dir "${split_dir}" \
  --big_h5ad "${BIG_H5AD}"

echo "Finished ${split_id}"
