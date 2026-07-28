#!/bin/bash
#SBATCH --job-name=prepC40
#SBATCH --output=logs/03_prepare_combined_reference_%A_%a.out
#SBATCH --array=1-10
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=512G

set -euo pipefail

PROJECT="${PROJECT_ROOT:?Set PROJECT_ROOT before running this script}"
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
SPLIT_ROOT=${PROJECT}/data/lupus_splits
BIG_H5AD=${PROJECT}/data/lupus/lupus.h5ad

R_SCRIPT="${SCRIPT_DIR}/03_prepare_combined_reference.R"
PY_SCRIPT="${SCRIPT_DIR}/03_prepare_combined_reference_h5ad.py"

mkdir -p "${PROJECT}/logs"

split_id=$(printf "split%02d" ${SLURM_ARRAY_TASK_ID})
SPLIT_DIR=${SPLIT_ROOT}/${split_id}

echo "Split: ${split_id}"
echo "Split dir: ${SPLIT_DIR}"

# 1) combined40 reference txt by concatenation
Rscript "${R_SCRIPT}" "${SPLIT_DIR}"

# 2) combined40 h5ad + h5ad_raw by subsetting big h5ad
python "${PY_SCRIPT}" \
  --split_dir "${SPLIT_DIR}" \
  --big_h5ad "${BIG_H5AD}"

# 3) combined40 scaden multisubject by copying
SCADEN_BASE="${SPLIT_DIR}/inputs/SC/scaden_multisubject"
mkdir -p "${SCADEN_BASE}/combined40"
rsync -a "${SCADEN_BASE}/managed/" "${SCADEN_BASE}/combined40/"
rsync -a "${SCADEN_BASE}/normal/"  "${SCADEN_BASE}/combined40/"

echo "Done: ${split_id}"
