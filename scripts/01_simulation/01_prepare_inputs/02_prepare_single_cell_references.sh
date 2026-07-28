#!/bin/bash
#SBATCH --job-name=prepSC
#SBATCH --output=logs/02_prepare_single_cell_references_%A_%a.out
#SBATCH --array=0-39
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=256G

set -euo pipefail

# --------------------
# EDIT THESE PATHS
# --------------------
PROJECT="${PROJECT_ROOT:?Set PROJECT_ROOT before running this script}"
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
SPLIT_ROOT=${PROJECT}/data/lupus_splits
BIG_H5AD=${PROJECT}/data/lupus/lupus.h5ad
PY="${SCRIPT_DIR}/02_prepare_single_cell_references.py"
LOGDIR=${PROJECT}/logs
# --------------------

mkdir -p "${LOGDIR}"

CONDS=(managed normal combined20 combined40)

# Decode array task id -> split + condition
split_index=$((SLURM_ARRAY_TASK_ID / 4))     # 0..9
cond_index=$((SLURM_ARRAY_TASK_ID % 4))      # 0..3

split_id=$(printf "split%02d" $((split_index + 1)))
cond=${CONDS[$cond_index]}

split_dir=${SPLIT_ROOT}/${split_id}

echo "Task: ${SLURM_ARRAY_TASK_ID}"
echo "Split: ${split_id}"
echo "Condition: ${cond}"
echo "Split dir: ${split_dir}"
echo "Big h5ad: ${BIG_H5AD}"

# If you need an environment:
# source activate toolbox

python "${PY}" \
  --split_dir "${split_dir}" \
  --big_h5ad "${BIG_H5AD}" \
  --condition "${cond}"

echo "Finished ${split_id} ${cond}"
