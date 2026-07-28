#!/bin/bash
#SBATCH --job-name=scaden
#SBATCH --output=logs/05_scaden_%A_%a.out
#SBATCH --array=0-3
#SBATCH --time=24:00:00
#SBATCH --mem=256G
#SBATCH --cpus-per-task=8

# Load modules or activate conda env if needed
source ~/.bashrc
source activate toolbox

# References
REF_FILES=("managed" "normal" "combined20" "combined40")
ref_name=${REF_FILES[$SLURM_ARRAY_TASK_ID]}

# Directories
outdir=${PROJECT_ROOT:?Set PROJECT_ROOT before running this script}/results/RealBulk_Scaden_hg19_salmon_timed/${ref_name}
bulk_file=${PROJECT_ROOT}/data/flowcytometry/hg19/salmon_counts_matrix_scaden.tsv
lupusout=${PROJECT_ROOT}/results/Lupus_Scaden_MultiSubject/${ref_name}

# Make working directory
mkdir -p ${outdir}
cd ${outdir}

# Simulate
# scaden simulate --data "$rawdata" -n 1000 --pattern "*_counts.txt"

# Process
# scaden process data.h5ad ${bulk_file}

# Train
# scaden train processed.h5ad --steps 5000 --model_dir model

start_time=$(date +%s)

# Predict
scaden predict --model_dir ${lupusout}/model ${bulk_file}

end_time=$(date +%s)
runtime=$((end_time - start_time))

echo "Start time: ${start_time}"
echo "End time: ${end_time}"

echo "Runtime for task ${SLURM_ARRAY_TASK_ID}: ${runtime} seconds"
