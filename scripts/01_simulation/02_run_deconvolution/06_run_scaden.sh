#!/bin/bash
#SBATCH --job-name=scaden_splits
#SBATCH --output=logs/08_Scaden_%A_%a.out
#SBATCH --array=0-39
#SBATCH --time=48:00:00
#SBATCH --mem=256G
#SBATCH --cpus-per-task=6

set -euo pipefail

PROJECT="${PROJECT_ROOT:?Set PROJECT_ROOT before running this script}"
SPLIT_ROOT="${PROJECT}/data/lupus_splits"
OUT_ROOT="${PROJECT}/results_splits"

CONDS=(managed normal combined20 combined40)

# Decode array task id -> split + condition
split_index=$((SLURM_ARRAY_TASK_ID / 4))     # 0..9
cond_index=$((SLURM_ARRAY_TASK_ID % 4))      # 0..3

split_id=$(printf "split%02d" $((split_index + 1)))
cond=${CONDS[$cond_index]}

split_dir="${SPLIT_ROOT}/${split_id}"

# Inputs
rawdata="${split_dir}/inputs/SC/scaden_multisubject/${cond}"
bulk_file="${split_dir}/inputs/bulk/all_mix_bulk.txt"

# Outputs
outdir="${OUT_ROOT}/${split_id}/Scaden_MultiSubject/${cond}"
mkdir -p "${outdir}"
cd "${outdir}"

echo "===================================="
echo "Task: ${SLURM_ARRAY_TASK_ID}"
echo "Split: ${split_id}"
echo "Condition: ${cond}"
echo "rawdata: ${rawdata}"
echo "bulk_file: ${bulk_file}"
echo "outdir: ${outdir}"
echo "Host: $(hostname)"
echo "CPUs: ${SLURM_CPUS_PER_TASK}"
echo "===================================="

# Safety checks
if [ ! -d "${rawdata}" ]; then
  echo "ERROR: rawdata folder not found: ${rawdata}" >&2
  exit 1
fi

if [ ! -f "${bulk_file}" ]; then
  echo "ERROR: bulk mixture file not found: ${bulk_file}" >&2
  exit 1
fi

start_time=$(date +%s)

# source ~/.bashrc
# conda activate toolbox

# Optional: cap threads so scaden doesn't oversubscribe
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export NUMEXPR_NUM_THREADS="${SLURM_CPUS_PER_TASK}"

# 1) Simulate training data
scaden simulate --data "${rawdata}" -n 1000 --pattern "*_counts.txt"

# 2) Process (creates processed.h5ad using mixture as "bulk" input)
scaden process data.h5ad "${bulk_file}"

# 3) Train
scaden train processed.h5ad --steps 5000 --model_dir model --seed 2025

# 4) Predict
scaden predict --model_dir model --seed 2025 "${bulk_file}"

end_time=$(date +%s)
runtime=$((end_time - start_time))

echo "------------------------------------"
echo "Start time (epoch): ${start_time}"
echo "End time   (epoch): ${end_time}"
echo "Runtime: ${runtime} seconds"
echo "------------------------------------"
