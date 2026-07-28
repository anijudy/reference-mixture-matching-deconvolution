#!/usr/bin/env python

import os
import argparse
import pickle

import scanpy as sc
import pandas as pd
import numpy as np
from Deconvolution.BLADE import Framework

PROJECT_ROOT = os.environ["PROJECT_ROOT"]

# -- argument parsing at top level --
parser = argparse.ArgumentParser(
    description="Run BLADE deconvolution on specified dataset"
)
parser.add_argument(
    "--dataset",
    choices=["managed", "normal", "combined20", "combined40"],
    required=True,
    help="Which dataset to process (maps to *_ref.h5ad file)"
)
parser.add_argument(
    "--jobs", type=int, default=20,
    help="Number of parallel jobs (Njob)"
)
args = parser.parse_args()

# -- load the chosen AnnData file --
base_h5ad_dir = os.path.join(PROJECT_ROOT, "data", "lupus", "subsets_raw")
h5ad_file = os.path.join(base_h5ad_dir, f"{args.dataset}_ref.h5ad")
adata = sc.read_h5ad(h5ad_file)

# -- preprocessing & signature building --
sc.pp.normalize_total(adata, target_sum=1e6)
sc.pp.log1p(adata)
df = pd.DataFrame(adata.X.toarray(),
                  index=adata.obs_names,
                  columns=adata.var_names)
df["celltype"] = adata.obs["author_cell_type"]
sig = df.groupby("celltype", observed=True)
X = sig.mean().T.values
stdX = sig.std().T.values

# -- load bulk Y, mask genes, set up hyperpars, etc. --
bulk_df = pd.read_csv(
    os.path.join(PROJECT_ROOT, "data", "flowcytometry", "hg19", "salmon_counts_cpm_scaden.tsv"),
    sep="\t", index_col=0
)
Y = bulk_df.values
# marker mask
var = X.var(axis=1)
keep_n = min(10000, X.shape[0])
idx = np.argsort(var)[-keep_n:]
Ind_Marker = np.zeros(X.shape[0], bool)
Ind_Marker[idx] = True
Ind_sample = np.ones(Y.shape[1], bool)

Alphas   = [1, 10]
Alpha0s  = [0.1, 1, 5]
Kappa0s  = [1, 0.5, 0.1]
SYs      = [1, 0.3, 0.5]
Nrep     = 3
Nrepfinal= 10
Njob     = args.jobs

# -- run BLADE --
final_obj, best_obj, best_set, outs = Framework(
    X, stdX, Y,
    Ind_Marker=Ind_Marker,
    Ind_sample=Ind_sample,
    Alphas=Alphas,
    Alpha0s=Alpha0s,
    Kappa0s=Kappa0s,
    SYs=SYs,
    Nrep=Nrep,
    Njob=Njob,
    Nrepfinal=Nrepfinal
)

# -- compute and save fractions & full results --
fractions = final_obj.ExpF(final_obj.Beta).T
frac_df = pd.DataFrame(
    fractions.T,
    index=bulk_df.columns,
    columns=adata.obs["author_cell_type"].cat.categories
)

out_dir = os.path.join(PROJECT_ROOT, "results", "RealBulk_BLADE_hg19_salmon_timed", args.dataset)
os.makedirs(out_dir, exist_ok=True)
frac_df.to_csv(f"{out_dir}/fractions.csv")
with open(f"{out_dir}/blade_results.pkl", "wb") as f:
    pickle.dump({
        "final_obj": final_obj,
        "best_obj": best_obj,
        "best_set": best_set,
        "outs": outs
    }, f)

print(f"Saved results to {out_dir}")
