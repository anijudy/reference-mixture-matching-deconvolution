#!/bin/bash
#SBATCH --job-name=make_splits              # appears in squeue / sacct
#SBATCH --time=48:00:00                # hh:mm:ss
#SBATCH --ntasks=1                     # one MPI task
#SBATCH --cpus-per-task=4              # 4 threads within that task
#SBATCH --mem=256G                      # total RAM
#SBATCH --output=logs/00_make_split_%A_%a.out   # jobname_jobID_taskID.out

source activate toolbox

start_time=$(date +%s)

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
Rscript "${SCRIPT_DIR}/01_create_splits.R"

end_time=$(date +%s)
runtime=$((end_time - start_time))

echo "Start time: ${start_time}"
echo "End time: ${end_time}"

echo "Runtime for task 01_create_splits: ${runtime} seconds"
