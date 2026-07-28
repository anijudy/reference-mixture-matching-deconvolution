#!/usr/bin/env python3
import argparse
from pathlib import Path
import os
import random
import numpy as np

SEED = 2025

# Best to set before importing tensorflow/dissect
os.environ["PYTHONHASHSEED"] = str(SEED)

# TensorFlow determinism flags (must be set before TF import)
os.environ["TF_DETERMINISTIC_OPS"] = "1"
os.environ["TF_CUDNN_DETERMINISTIC"] = "1"

random.seed(SEED)
np.random.seed(SEED)

import tensorflow as tf
tf.random.set_seed(SEED)

import dissect

PROJECT_ROOT = Path(os.environ["PROJECT_ROOT"])

parser = argparse.ArgumentParser(
    description="Run one DISSECT job for a given split and condition"
)
parser.add_argument("--split_dir", required=True, type=Path,
                    help=".../data/lupus_splits/splitXX")
parser.add_argument(
    "--experiment",
    required=True,
    choices=["managed", "normal", "combined20", "combined40"],
    help="Which reference subset to use"
)
args = parser.parse_args()

split_dir = args.split_dir
exp = args.experiment

# ---- inputs ----
ref_file = split_dir / "inputs" / "SC" / "h5ad_raw" / f"{exp}_ref.h5ad"
if not ref_file.exists():
    raise FileNotFoundError(f"Reference file not found: {ref_file}")

mix_file = split_dir / "inputs" / "bulk" / "all_mix_bulk.txt"
if not mix_file.exists():
    raise FileNotFoundError(f"Mixture file not found: {mix_file}")

# ---- outputs ----
out_dir = PROJECT_ROOT / "results_splits" / split_dir.name / "DISSECT" / exp
out_dir.mkdir(parents=True, exist_ok=True)

print(f"[INFO] split_dir = {split_dir}")
print(f"[INFO] experiment = {exp}")
print(f"[INFO] ref_file = {ref_file}")
print(f"[INFO] mixture = {mix_file}")
print(f"[INFO] out_dir = {out_dir}")

# ---- config ----
cfg = dissect.config.copy()
cfg["experiment_folder"] = str(out_dir)

# simulate bulk-like training data from sc reference
cfg["simulation_params"]["type"] = "bulk"
cfg["simulation_params"]["scdata"] = str(ref_file)
cfg["simulation_params"]["celltype_col"] = "author_cell_type"
cfg["simulation_params"]["batch_col"] = "donor_id"
cfg["simulation_params"]["save_expr"] = True
cfg["simulation_params"]["n_samples"] = 450

# deconvolution on real bulk mixture
cfg["deconv_params"]["test_dataset"] = str(mix_file)
cfg["deconv_params"]["test_dataset_format"] = "txt"
cfg["deconv_params"]["normalize_simulated"] = None

# ---- run pipeline ----
dissect.simulate(cfg)
dissect.dataset(cfg)
dissect.run_dissect_frac(cfg)

print("[OK] DISSECT finished.")
