#!/usr/bin/env bash
#SBATCH --job-name=music
#SBATCH --output=logs/02_MuSiC_%A_%a.out
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G
#SBATCH --array=0-3

REFS=(managed normal combined20 combined40)
ref=${REFS[$SLURM_ARRAY_TASK_ID]}

source activate toolbox

start_time=$(date +%s)

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
Rscript "${SCRIPT_DIR}/02_run_music.R" "$ref"

end_time=$(date +%s)
runtime=$((end_time - start_time))

echo "Start time: ${start_time}"
echo "End time: ${end_time}"

echo "Runtime for task ${SLURM_ARRAY_TASK_ID}: ${runtime} seconds"
