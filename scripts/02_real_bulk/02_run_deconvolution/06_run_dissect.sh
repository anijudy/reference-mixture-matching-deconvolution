#!/usr/bin/env bash
#SBATCH --job-name=lupus_dissect
#SBATCH --output=logs/06_diss_%A_%a.out
#SBATCH --time=36:00:00
#SBATCH --mem=512G
#SBATCH --array=0-3

# map SLURM_ARRAY_TASK_ID → experiment name
EXPS=(managed normal combined20 combined40)
EXP=${EXPS[$SLURM_ARRAY_TASK_ID]}

echo "[$(date)] Starting experiment: $EXP"

source activate dissect

start_time=$(date +%s)

# Note: if we create the folder on our own, the results will be written to the working directory
# mkdir -p /results/RealBulk_DISSECT_hg19_salmon/${EXP}
# run the Python script
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
python "${SCRIPT_DIR}/06_run_dissect.py" --experiment "$EXP"

end_time=$(date +%s)
runtime=$((end_time - start_time))

echo "Start time: ${start_time}"
echo "End time: ${end_time}"

echo "Runtime for task ${SLURM_ARRAY_TASK_ID}: ${runtime} seconds"
