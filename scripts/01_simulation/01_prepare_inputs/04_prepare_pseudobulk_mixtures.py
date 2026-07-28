#!/usr/bin/env python3
from pathlib import Path
import argparse

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse


def load_cell_ids(csv_path: Path, col: str = "index") -> np.ndarray:
    df = pd.read_csv(csv_path)
    if col not in df.columns:
        raise ValueError(f"Column '{col}' not found in {csv_path}. Found: {list(df.columns)}")
    return df[col].astype(str).values


def get_raw_counts_matrix(adata):
    """Prefer raw counts in adata.raw.X; else fall back to adata.X."""
    if adata.raw is not None:
        return adata.raw.X
    return adata.X


def get_gene_names(adata) -> np.ndarray:
    if adata.raw is not None:
        return np.array(adata.raw.var_names, dtype=object)
    return np.array(adata.var_names, dtype=object)


def pseudobulk_sum_by_donor(X, donors: np.ndarray):
    """
    Sum counts by donor efficiently.
    X: cells x genes (sparse or dense)
    donors: length = n_cells
    Returns:
      donor_ids (n_donors,)
      bulk_counts (n_donors x n_genes) dense np.ndarray
    """
    donor_ids, donor_codes = np.unique(donors, return_inverse=True)
    n_donors = donor_ids.shape[0]
    n_cells = donors.shape[0]

    A = sparse.csr_matrix(
        (np.ones(n_cells, dtype=np.float32), (donor_codes, np.arange(n_cells))),
        shape=(n_donors, n_cells),
    )

    if sparse.issparse(X):
        bulk = (A @ X).toarray()
    else:
        bulk = A @ np.asarray(X)

    return donor_ids, bulk


def write_bulk_counts_csv(genes, donor_ids, bulk_counts, out_csv: Path):
    """
    Write raw pseudobulk counts as donors x genes in CSV.
    Output columns: donor_id + genes
    """
    out_csv.parent.mkdir(parents=True, exist_ok=True)

    df = pd.DataFrame(bulk_counts, index=donor_ids, columns=genes)
    df.insert(0, "donor_id", df.index)
    df.reset_index(drop=True, inplace=True)
    df.to_csv(out_csv, index=False)
    print(f"[bulk_counts] wrote {out_csv} (donors={len(donor_ids)}, genes={len(genes)})")


def write_pseudobulk_cpm_txt(genes, donor_ids, bulk_counts, out_tsv: Path):
    """
    Write CPM pseudobulk in CSx-style format: GeneSymbol + donor columns.
    File is genes x donors.
    """
    out_tsv.parent.mkdir(parents=True, exist_ok=True)

    lib_sizes = bulk_counts.sum(axis=1)
    lib_sizes[lib_sizes == 0] = 1.0
    bulk_cpm = (bulk_counts / lib_sizes[:, None]) * 1e6  # donors x genes

    df = pd.DataFrame(bulk_cpm.T, index=genes, columns=donor_ids)  # genes x donors
    df.insert(0, "GeneSymbol", df.index)
    df.to_csv(out_tsv, sep="\t", index=False)
    print(f"[pseudobulk_cpm] wrote {out_tsv} (genes={df.shape[0]}, donors={df.shape[1]-1})")


def write_all_mix_bulk_txt(genes, donor_ids, bulk_counts, out_txt: Path):
    """
    Write raw mixture matrix for Scaden/DISSECT (your all_mix_bulk.txt).
    We'll use: GeneSymbol + donor columns, genes x donors, tab-delimited.
    (Same shape as CPM file, but raw counts.)
    """
    out_txt.parent.mkdir(parents=True, exist_ok=True)

    df = pd.DataFrame(bulk_counts.T, index=genes, columns=donor_ids)  # genes x donors
    df.insert(0, "GeneSymbol", df.index)
    df.to_csv(out_txt, sep="\t", index=False)
    print(f"[all_mix_bulk] wrote {out_txt} (genes={df.shape[0]}, donors={df.shape[1]-1})")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--split_dir", required=True, type=Path)
    ap.add_argument("--big_h5ad", required=True, type=Path)
    ap.add_argument("--cell_list_col", default="index")
    ap.add_argument("--donor_col", default="donor_id")
    args = ap.parse_args()

    split_dir = args.split_dir

    # Inputs
    truth_cell_lists = split_dir / "truth" / "cell_lists"
    managed_csv = truth_cell_lists / "lupus_managed_mix_cells.csv"
    normal_csv  = truth_cell_lists / "lupus_normal_mix_cells.csv"

    if not managed_csv.exists():
        raise FileNotFoundError(managed_csv)
    if not normal_csv.exists():
        raise FileNotFoundError(normal_csv)

    # Outputs
    out_dir = split_dir / "inputs" / "bulk"
    out_dir.mkdir(parents=True, exist_ok=True)

    out_managed_csv = out_dir / "managed_mix_bulk_counts.csv"
    out_normal_csv  = out_dir / "normal_mix_bulk_counts.csv"
    out_all_mix_txt = out_dir / "all_mix_bulk.txt"
    out_cpm_tsv     = out_dir / "pseudobulk_cpm_counts.txt"

    print(f"Split: {split_dir.name}")
    print(f"Reading big h5ad: {args.big_h5ad}")
    adata = sc.read_h5ad(args.big_h5ad)

    # Load selected mix cells
    managed_cells = load_cell_ids(managed_csv, col=args.cell_list_col)
    normal_cells  = load_cell_ids(normal_csv,  col=args.cell_list_col)

    # Subset to each group separately (keeps outputs separate)
    genes = get_gene_names(adata)

    # ---- managed mix ----
    mask_m = adata.obs_names.isin(managed_cells)
    if int(mask_m.sum()) == 0:
        raise ValueError(f"No matched managed mix cells using {managed_csv}")
    ad_m = adata[mask_m].copy()
    Xm = get_raw_counts_matrix(ad_m)
    donors_m = ad_m.obs[args.donor_col].astype(str).values
    donor_ids_m, bulk_m = pseudobulk_sum_by_donor(Xm, donors_m)
    write_bulk_counts_csv(genes=get_gene_names(ad_m), donor_ids=donor_ids_m, bulk_counts=bulk_m, out_csv=out_managed_csv)

    # ---- normal mix ----
    mask_n = adata.obs_names.isin(normal_cells)
    if int(mask_n.sum()) == 0:
        raise ValueError(f"No matched normal mix cells using {normal_csv}")
    ad_n = adata[mask_n].copy()
    Xn = get_raw_counts_matrix(ad_n)
    donors_n = ad_n.obs[args.donor_col].astype(str).values
    donor_ids_n, bulk_n = pseudobulk_sum_by_donor(Xn, donors_n)
    write_bulk_counts_csv(genes=get_gene_names(ad_n), donor_ids=donor_ids_n, bulk_counts=bulk_n, out_csv=out_normal_csv)

    # ---- combined mix (managed + normal) for CPM + all_mix_bulk ----
    all_cells = np.unique(np.concatenate([managed_cells, normal_cells]))
    mask_all = adata.obs_names.isin(all_cells)
    if int(mask_all.sum()) == 0:
        raise ValueError("No matched mix cells for combined set.")
    ad_all = adata[mask_all].copy()
    Xall = get_raw_counts_matrix(ad_all)
    donors_all = ad_all.obs[args.donor_col].astype(str).values
    donor_ids_all, bulk_all = pseudobulk_sum_by_donor(Xall, donors_all)

    # Note: gene names must match bulk_all columns
    genes_all = get_gene_names(ad_all)

    write_all_mix_bulk_txt(genes_all, donor_ids_all, bulk_all, out_all_mix_txt)
    write_pseudobulk_cpm_txt(genes_all, donor_ids_all, bulk_all, out_cpm_tsv)

    print("Done.")


if __name__ == "__main__":
    main()
