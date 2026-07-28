#!/bin/bash
#SBATCH --job-name=MuSiC2_splits
#SBATCH --array=0-39
#SBATCH --time=48:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=6
#SBATCH --mem=256G
#SBATCH --output=logs/02_run_music2_%A_%a.out

set -euo pipefail

# --------------------
# Paths
# --------------------
PROJECT="${PROJECT_ROOT:?Set PROJECT_ROOT before running this script}"
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
SPLIT_ROOT="${PROJECT}/data/lupus_splits"
OUT_ROOT="${PROJECT}/results_splits"
R_SCRIPT="${SCRIPT_DIR}/02_run_music2.R"

CONDS=(managed normal combined20 combined40)

# --------------------
# Decode array ID
# --------------------
split_index=$((SLURM_ARRAY_TASK_ID / 4))     # 0..9
cond_index=$((SLURM_ARRAY_TASK_ID % 4))      # 0..3

split_id=$(printf "split%02d" $((split_index + 1)))
cond=${CONDS[$cond_index]}

split_dir="${SPLIT_ROOT}/${split_id}"

h5ad_path="${split_dir}/inputs/SC/h5ad_raw/${cond}_ref.h5ad"
control_csv="${split_dir}/inputs/bulk/normal_mix_bulk_counts.csv"
case_csv="${split_dir}/inputs/bulk/managed_mix_bulk_counts.csv"

out_rds="${OUT_ROOT}/${split_id}/MuSiC2/${cond}_est.rds"

echo "===================================="
echo "Task ID: ${SLURM_ARRAY_TASK_ID}"
echo "Split: ${split_id}"
echo "Condition: ${cond}"
echo "h5ad_raw: ${h5ad_path}"
echo "control: ${control_csv}"
echo "case: ${case_csv}"
echo "output: ${out_rds}"
echo "===================================="

# --------------------
# Runtime tracking
# --------------------
start_time=$(date +%s)

# source ~/.bashrc
# conda activate toolbox

Rscript "${R_SCRIPT}" "${h5ad_path}" "${control_csv}" "${case_csv}" "${out_rds}"

end_time=$(date +%s)
runtime=$((end_time - start_time))

echo "------------------------------------"
echo "Start time (epoch): ${start_time}"
echo "End time   (epoch): ${end_time}"
echo "Runtime: ${runtime} seconds"
echo "------------------------------------"
