#!/bin/bash
#SBATCH --job-name=csx_splits
#SBATCH --array=0-79
#SBATCH --time=48:00:00
#SBATCH --mem=256G
#SBATCH --cpus-per-task=6
#SBATCH --output=logs/01_run_cibersortx_%A_%a.out

set -euo pipefail

# --------------------
# Paths
# --------------------
PROJECT="${PROJECT_ROOT:?Set PROJECT_ROOT before running this script}"
SPLIT_ROOT="${PROJECT}/data/lupus_splits"
OUT_ROOT="${PROJECT}/results_splits"

# --------------------
# Per-task decoding
# --------------------
# 10 splits, 8 CSx settings per split
SPLIT_INDEX=$((SLURM_ARRAY_TASK_ID / 8))      # 0..9
INNER_ID=$((SLURM_ARRAY_TASK_ID % 8))         # 0..7

split_id=$(printf "split%02d" $((SPLIT_INDEX + 1)))
split_dir="${SPLIT_ROOT}/${split_id}"

input="${split_dir}/inputs/SC/reference_txt"                   # contains all input files
output="${OUT_ROOT}/${split_id}/CSx"

# --------------------
# CSx settings (8 combos)
# --------------------
references=("managed_reference.txt" "normal_reference.txt" "combined20_reference.txt" "combined40_reference.txt")
rmbatchSmode_opts=("TRUE" "FALSE")

reference_labels=("Managed" "Normal" "Combined20" "Combined40")
mode_labels=("S" "NS")

ref_index=$((INNER_ID / 2))                   # 0..3
mode_index=$((INNER_ID % 2))                  # 0..1

reference=${references[$ref_index]}
rmbatchSmode=${rmbatchSmode_opts[$mode_index]}

ref_label=${reference_labels[$ref_index]}
mode_label=${mode_labels[$mode_index]}

# --------------------
# Files relative to /src/data
# --------------------

# Ensure mixture is in the same folder as refsample
# (CSx container sometimes fails path validation otherwise)
# Pre-copied the pseudobulk_cpm_counts.txt into the reference_txt folder in previous runs.

mixture="pseudobulk_cpm_counts.txt"

# Output per condition/mode
subout="${output}/${ref_label}_${mode_label}"
mkdir -p "${subout}"

echo "===================================="
echo "Task: ${SLURM_ARRAY_TASK_ID}"
echo "Split: ${split_id}"
echo "Input: ${input}"
echo "Output: ${subout}"
echo "Reference: ${reference}"
echo "Mixture: ${mixture}"
echo "rmbatchSmode: ${rmbatchSmode}"
echo "===================================="

start_time=$(date +%s)

# Run CSx
apptainer exec \
    --bind ${input}:/src/data \
    --bind ${subout}:/src/outdir \
    docker://cibersortx/fractions /src/CIBERSORTxFractions \
    --username "${CIBERSORTX_USERNAME:?Set CIBERSORTX_USERNAME}" --token "${CIBERSORTX_TOKEN:?Set CIBERSORTX_TOKEN}" \
    --single_cell TRUE \
    --refsample ${reference} \
    --mixture ${mixture} \
    --rmbatchSmode ${rmbatchSmode} \
    --perm 100 --fraction 0 \
    --verbose TRUE

end_time=$(date +%s)
runtime=$((end_time - start_time))

echo "Runtime for task ${SLURM_ARRAY_TASK_ID}: ${runtime} seconds"
