PROJECT="${PROJECT_ROOT:?Set PROJECT_ROOT before running this script}"
RESULT_ROOT="${PROJECT}/results_splits"

for d in experiment_*; do

  if [ -f "$d/main_config.json" ]; then

    # Extract split from scdata path
    scdata=$(jq -r '.simulation_params.scdata' "$d/main_config.json")
    split=$(echo "$scdata" | grep -o 'split[0-9][0-9]')

    # Extract condition from reference filename
    ref=$(jq -r '.simulation_params.scdata' "$d/main_config.json")

    if [[ "$ref" == *managed* ]]; then cond="managed"; fi
    if [[ "$ref" == *normal* ]]; then cond="normal"; fi
    if [[ "$ref" == *combined20* ]]; then cond="combined20"; fi
    if [[ "$ref" == *combined40* ]]; then cond="combined40"; fi

    dest="${RESULT_ROOT}/${split}/DISSECT/${cond}"

    echo "Moving $d → $dest"

    mkdir -p "$dest"

    # Move contents only
    mv "$d"/* "$dest"/

    # Remove empty experiment folder
    rmdir "$d"

  fi

done
