#!/bin/bash
#SBATCH --job-name=InstaPrism
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=256G
#SBATCH --array=0-3
#SBATCH --output=logs/04_InstaPrism_%A_%a.out

# Load modules or activate conda if needed
source ~/.bashrc
source activate toolbox

# Reference names array
refs=("managed" "normal" "combined20" "combined40")
ref_name=${refs[$SLURM_ARRAY_TASK_ID]}

start_time=$(date +%s)

# Run R script
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
Rscript "${SCRIPT_DIR}/04_run_instaprism.R" "$ref_name"

end_time=$(date +%s)
runtime=$((end_time - start_time))

echo "Start time: ${start_time}"
echo "End time: ${end_time}"

echo "Runtime for task ${SLURM_ARRAY_TASK_ID}: ${runtime} seconds"
