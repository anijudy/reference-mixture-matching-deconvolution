#!/bin/bash

#SBATCH --job-name=blade_deconv            # Job name
#SBATCH --output=logs/03_blade_%A_%a.out
#SBATCH --array=0-3                          # Array indices 0 to 3 for four datasets
#SBATCH --cpus-per-task=20                  # CPUs per task (match Njob)
#SBATCH --mem=500G                          # Memory per node (adjust as needed)
#SBATCH --time=24:00:00                     # Time limit (D-HH:MM:SS)

# Activate your environment (change 'myenv' to your env name)
source activate BLADE

# Map array index to dataset name
datasets=(managed normal combined20 combined40)
dataset=${datasets[$SLURM_ARRAY_TASK_ID]}

echo "Running BLADE on dataset: $dataset"
echo "Host: $(hostname)"
echo "CPUs: $SLURM_CPUS_PER_TASK"

start_time=$(date +%s)

# Determine script directory and run
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
python "${SCRIPT_DIR}/03_run_blade.py" --dataset "$dataset" --jobs "$SLURM_CPUS_PER_TASK"

end_time=$(date +%s)
runtime=$((end_time - start_time))

echo "Start time: ${start_time}"
echo "End time: ${end_time}"

echo "Runtime for task ${SLURM_ARRAY_TASK_ID}: ${runtime} seconds"
