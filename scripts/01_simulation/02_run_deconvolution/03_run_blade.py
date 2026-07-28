#!/usr/bin/env python3
import argparse
import os
import pickle
from pathlib import Path

import random
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from Deconvolution.BLADE import Framework

PROJECT_ROOT = Path(os.environ["PROJECT_ROOT"])


def compute_mean_std_by_group(X, groups):
    """
    Compute per-gene mean and std for each group, without densifying all cells.
    X: cells x genes (CSR/CSC or ndarray)
    groups: array-like length n_cells, group label per cell
    Returns:
      mean_gk: genes x K
      std_gk : genes x K
      group_levels: list of group names in column order
    """
    groups = pd.Categorical(groups)
    levels = list(groups.categories)
    n_genes = X.shape[1]
    K = len(levels)

    mean_gk = np.zeros((n_genes, K), dtype=np.float64)
    std_gk  = np.zeros((n_genes, K), dtype=np.float64)

    # work in CSC for efficient column operations if sparse
    if sparse.issparse(X):
        Xc = X.tocsc()
    else:
        Xc = X

    for k, lev in enumerate(levels):
        idx = np.where(groups == lev)[0]
        if idx.size == 0:
            raise ValueError(f"No cells for group '{lev}'")

        # slice cells
        Xk = Xc[idx, :] if not sparse.issparse(Xc) else Xc[idx, :]

        # mean across cells (axis=0 -> genes)
        if sparse.issparse(Xk):
            m = np.asarray(Xk.mean(axis=0)).ravel()
            # variance = E[x^2] - (E[x])^2
            ex2 = np.asarray(Xk.power(2).mean(axis=0)).ravel()
            v = np.maximum(ex2 - m * m, 0.0)
            s = np.sqrt(v)
        else:
            m = Xk.mean(axis=0)
            s = Xk.std(axis=0, ddof=0)

        mean_gk[:, k] = m
        std_gk[:, k] = s

    return mean_gk, std_gk, levels


def main():
    ap = argparse.ArgumentParser(description="Run BLADE per split/condition")
    ap.add_argument("--split_dir", required=True, type=Path,
                    help=".../data/lupus_splits/splitXX")
    ap.add_argument("--dataset", choices=["managed", "normal", "combined20", "combined40"],
                    required=True)
    ap.add_argument("--jobs", type=int, default=20)
    ap.add_argument("--keep_genes", type=int, default=10000,
                    help="Number of marker genes to keep by variance across cell types")
    args = ap.parse_args()

    SEED = 123
    random.seed(SEED)
    np.random.seed(SEED)

    split_dir = args.split_dir
    dataset = args.dataset

    h5ad_file = split_dir / "inputs" / "SC" / "h5ad_raw" / f"{dataset}_ref.h5ad"
    bulk_file = split_dir / "inputs" / "bulk" / "pseudobulk_cpm_counts.txt"

    if not h5ad_file.exists():
        raise FileNotFoundError(h5ad_file)
    if not bulk_file.exists():
        raise FileNotFoundError(bulk_file)

    # output
    out_dir = PROJECT_ROOT / "results_splits" / split_dir.name / "BLADE" / dataset
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f"[INFO] split_dir: {split_dir}")
    print(f"[INFO] dataset: {dataset}")
    print(f"[INFO] h5ad_raw: {h5ad_file}")
    print(f"[INFO] bulk: {bulk_file}")
    print(f"[INFO] out_dir: {out_dir}")

    # Load SC data (raw counts already in X)
    adata = sc.read_h5ad(h5ad_file)

    # BLADE uses signature on CPM log1p normalized expression
    sc.pp.normalize_total(adata, target_sum=1e6)
    sc.pp.log1p(adata)

    X_cells_genes = adata.X  # cells x genes (likely sparse)

    # Compute cell-type means/std per gene
    celltypes = adata.obs["author_cell_type"]
    mean_gk, std_gk, ct_levels = compute_mean_std_by_group(X_cells_genes, celltypes)

    # mean_gk is genes x K already
    X = mean_gk
    stdX = std_gk

    # Load bulk (genes x donors)
    bulk_df = pd.read_csv(bulk_file, sep="\t", index_col=0)
    Y = bulk_df.values  # genes x samples

    # Marker mask: pick top genes by variance across cell types
    var = X.var(axis=1)
    keep_n = min(args.keep_genes, X.shape[0])
    idx = np.argsort(var)[-keep_n:]
    Ind_Marker = np.zeros(X.shape[0], dtype=bool)
    Ind_Marker[idx] = True
    Ind_sample = np.ones(Y.shape[1], dtype=bool)

    # Hyperparameters (same as your original)
    Alphas   = [1, 10]
    Alpha0s  = [0.1, 1, 5]
    Kappa0s  = [1, 0.5, 0.1]
    SYs      = [1, 0.3, 0.5]
    Nrep     = 3
    Nrepfinal= 10
    Njob     = args.jobs

    # Run BLADE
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

    fractions = final_obj.ExpF(final_obj.Beta).T  # (K x samples) or (samples x K) depends; keep your logic below

    # Your original saved: index=bulk_df.columns (donors), columns=celltype categories
    frac_df = pd.DataFrame(
        fractions.T,
        index=bulk_df.columns,
        columns=ct_levels
    )

    frac_df.to_csv(out_dir / "fractions.csv")

    with open(out_dir / "blade_results.pkl", "wb") as f:
        pickle.dump(
            {"final_obj": final_obj, "best_obj": best_obj, "best_set": best_set, "outs": outs},
            f,
            protocol=pickle.HIGHEST_PROTOCOL
        )

    print(f"[OK] Saved results to {out_dir}")


if __name__ == "__main__":
    main()
