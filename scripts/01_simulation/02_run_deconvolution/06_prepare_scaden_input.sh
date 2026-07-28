#!/bin/bash
#SBATCH --job-name=scaden_prep
#SBATCH --output=logs/08_prep_split_%a.out
#SBATCH --array=1-10
#SBATCH --time=4:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=4

# Create logs directory if it doesn't exist
mkdir -p logs

# Print job information
echo "=========================================="
echo "Job ID: $SLURM_JOB_ID"
echo "Array Task ID: $SLURM_ARRAY_TASK_ID"
echo "Running on node: $(hostname)"
echo "Start time: $(date)"
echo "=========================================="

# Activate conda environment (adjust to your environment name)
# source ~/.bashrc
# conda activate base  # or your specific environment name

# Run the Python script with the array task ID as the split number
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
python "${SCRIPT_DIR}/06_prepare_scaden_input.py" "$SLURM_ARRAY_TASK_ID"

# Print completion information
echo "=========================================="
echo "End time: $(date)"
echo "Split $SLURM_ARRAY_TASK_ID completed"
echo "=========================================="
