#!/usr/bin/env python3
import os
import argparse
import dissect
import scanpy as sc

PROJECT_ROOT = os.environ["PROJECT_ROOT"]

# — parse the experiment name —
parser = argparse.ArgumentParser(
    description="Run one DISSECT deconvolution job on the PBMC real data"
)
parser.add_argument(
    "--experiment",
    required=True,
    choices=["managed", "normal", "combined20", "combined40"],
    help="Which reference subset to use"
)
args = parser.parse_args()
exp = args.experiment

# — locate the reference file —
ref_dir = os.path.join(PROJECT_ROOT, "data", "lupus", "subsets_raw")
# See data preparation step in 250715_Lupus_DISSECT
ref_file = os.path.join(ref_dir, f"{exp}_ref.h5ad")

# — prepare the output folder —
base_out = os.path.join(PROJECT_ROOT, "results", "RealBulk_DISSECT_hg19_salmon_timed")
out_dir = os.path.join(base_out, exp)

# — copy & tweak the default DISSECT config —
cfg = dissect.config.copy()
cfg["experiment_folder"] = out_dir

# - simulate data -
cfg["simulation_params"]["type"] = "bulk"
cfg["simulation_params"]["scdata"] = ref_file
cfg["simulation_params"]["celltype_col"] = "author_cell_type"
cfg["simulation_params"]["batch_col"] = "donor_id"
cfg["simulation_params"]["save_expr"] = True
cfg["simulation_params"]["n_samples"] = 450
dissect.simulate(cfg)

# set up deconvolution parameters
cfg["deconv_params"]["test_dataset"]         = os.path.join(PROJECT_ROOT, "data", "flowcytometry", "hg19", "salmon_counts_matrix_scaden.tsv")
cfg["deconv_params"]["test_dataset_format"]  = "txt"
cfg["deconv_params"]["normalize_simulated"]  = None

# — run DISSECT steps —
dissect.dataset(cfg)
dissect.run_dissect_frac(cfg)
