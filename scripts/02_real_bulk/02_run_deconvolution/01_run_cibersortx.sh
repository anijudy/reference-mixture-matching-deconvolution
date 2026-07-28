#!/bin/bash
#SBATCH --job-name=csx_array
#SBATCH --array=0-7
#SBATCH --time=48:00:00
#SBATCH --mem=256G
#SBATCH --cpus-per-task=6
#SBATCH --output=logs/01_csx_%A_%a.out

# Define your inputs
input="${PROJECT_ROOT:?Set PROJECT_ROOT before running this script}/data/flowcytometry/hg19"
output="${PROJECT_ROOT}/results/RealBulk_CSx_hg19_salmon_timed"
mixture="salmon_counts_cpm.tsv"

# Before running, we need to have all reference txt files copied into hg19 directory.

# Define reference files and mode options
references=("managed_reference.txt" "normal_reference.txt" "combined_reference_20.txt" "combined_reference_40.txt")
rmbatchSmode_opts=("TRUE" "FALSE")

reference_labels=("Managed" "Normal" "Combined20" "Combined40")
mode_labels=("S" "NS")

# Compute indices
ref_index=$((SLURM_ARRAY_TASK_ID / 2))
mode_index=$((SLURM_ARRAY_TASK_ID % 2))

reference=${references[$ref_index]}
rmbatchSmode=${rmbatchSmode_opts[$mode_index]}

ref_label=${reference_labels[$ref_index]}
mode_label=${mode_labels[$mode_index]}

# Create an output subdir per condition (optional but helpful)
subout="${output}/${ref_label}_${mode_label}"
mkdir -p "$subout"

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

echo "Start time: ${start_time}"
echo "End time: ${end_time}"

echo "Runtime for task ${SLURM_ARRAY_TASK_ID}: ${runtime} seconds"
