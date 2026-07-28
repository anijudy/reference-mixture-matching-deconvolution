#!/bin/bash
#SBATCH --job-name=InstaPrism_splits
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=6
#SBATCH --mem=256G
#SBATCH --array=0-39
#SBATCH --output=logs/04_run_instaprism_%A_%a.out

set -euo pipefail

PROJECT="${PROJECT_ROOT:?Set PROJECT_ROOT before running this script}"
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
SPLIT_ROOT="${PROJECT}/data/lupus_splits"
R_SCRIPT="${SCRIPT_DIR}/04_run_instaprism.R"

CONDS=(managed normal combined20 combined40)

split_index=$((SLURM_ARRAY_TASK_ID / 4))     # 0..9
cond_index=$((SLURM_ARRAY_TASK_ID % 4))      # 0..3

split_id=$(printf "split%02d" $((split_index + 1)))
cond=${CONDS[$cond_index]}
split_dir="${SPLIT_ROOT}/${split_id}"

echo "===================================="
echo "Task: ${SLURM_ARRAY_TASK_ID}"
echo "Split: ${split_id}"
echo "Condition: ${cond}"
echo "Split dir: ${split_dir}"
echo "===================================="

start_time=$(date +%s)

# source ~/.bashrc
# conda activate toolbox

Rscript "${R_SCRIPT}" "${split_dir}" "${cond}"

end_time=$(date +%s)
runtime=$((end_time - start_time))

echo "------------------------------------"
echo "Start time (epoch): ${start_time}"
echo "End time   (epoch): ${end_time}"
echo "Runtime: ${runtime} seconds"
echo "------------------------------------"
