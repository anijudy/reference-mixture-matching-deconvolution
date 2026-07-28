#!/usr/bin/env python3
from pathlib import Path
import argparse

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse


def load_cell_ids(csv_path: Path, col: str = "index") -> np.ndarray:
    """Read cell IDs from a CSV column (default: 'index')."""
    df = pd.read_csv(csv_path)
    if col not in df.columns:
        raise ValueError(f"Column '{col}' not found in {csv_path}. Found: {list(df.columns)}")
    return df[col].astype(str).values


def get_raw_counts_matrix(adata):
    """
    Return raw counts matrix (cells x genes).
    Prefer adata.raw.X if available; otherwise fall back to adata.X.
    """
    if adata.raw is not None:
        return adata.raw.X
    return adata.X


def get_gene_names(adata):
    """Return gene names corresponding to the counts matrix."""
    if adata.raw is not None:
        return np.array(adata.raw.var_names, dtype=object)
    return np.array(adata.var_names, dtype=object)


def write_reference_txt(adata_sub, out_tsv: Path, cell_type_col: str = "author_cell_type"):
    """
    Write CSx/InstaPrism reference txt:
      Row1: GeneSymbol + cell-type labels (one per cell)
      Rows2+: raw counts (genes x cells)
    """
    out_tsv.parent.mkdir(parents=True, exist_ok=True)

    X = get_raw_counts_matrix(adata_sub)  # cells x genes
    if sparse.issparse(X):
        X = X.toarray()
    else:
        X = np.asarray(X)

    genes = get_gene_names(adata_sub)  # length = n_genes
    cell_types = adata_sub.obs[cell_type_col].astype(str).values  # length = n_cells

    mat = X.T  # genes x cells

    out = np.empty((mat.shape[0] + 1, mat.shape[1] + 1), dtype=object)
    out[0, 0] = "GeneSymbol"
    out[0, 1:] = cell_types
    out[1:, 0] = genes
    out[1:, 1:] = mat

    pd.DataFrame(out).to_csv(out_tsv, sep="\t", index=False, header=False)
    print(f"[reference_txt] wrote {out_tsv} (genes={mat.shape[0]}, cells={mat.shape[1]})")


def write_h5ad_files(adata_sub, out_h5ad: Path, out_h5ad_raw: Path):
    """
    Write:
      - out_h5ad: subset as-is
      - out_h5ad_raw: same subset but with X replaced by raw counts
    """
    out_h5ad.parent.mkdir(parents=True, exist_ok=True)
    out_h5ad_raw.parent.mkdir(parents=True, exist_ok=True)

    adata_sub.write(out_h5ad)
    print(f"[h5ad] wrote {out_h5ad}")

    Xraw = get_raw_counts_matrix(adata_sub)
    ad_raw = adata_sub.copy()
    ad_raw.X = Xraw
    ad_raw.raw = None  # avoid duplicating raw twice
    ad_raw.write(out_h5ad_raw)
    print(f"[h5ad_raw] wrote {out_h5ad_raw}")


def write_scaden_multisubject(
    adata_sub,
    out_dir: Path,
    donor_col: str = "donor_id",
    cell_type_col: str = "author_cell_type",
):
    """
    Write Scaden multi-subject inputs for this condition:
      - {donor}_counts.txt (genes x cells, tab-separated)
      - {donor}_celltypes.txt (one label per cell, no header)
    Uses raw counts.
    """
    out_dir.mkdir(parents=True, exist_ok=True)

    donors = adata_sub.obs[donor_col].astype(str).values
    unique_donors = pd.unique(donors)

    genes = get_gene_names(adata_sub)

    X = get_raw_counts_matrix(adata_sub)  # cells x genes (sparse or dense)

    for donor in unique_donors:
        mask = donors == donor
        sub = adata_sub[mask].copy()

        Xd = get_raw_counts_matrix(sub)
        if sparse.issparse(Xd):
            Xd = Xd.toarray()
        else:
            Xd = np.asarray(Xd)

        # genes x cells
        counts_gxc = pd.DataFrame(Xd.T, index=get_gene_names(sub), columns=sub.obs_names)
        counts_gxc.to_csv(out_dir / f"{donor}_counts.txt", sep="\t")

        sub.obs[cell_type_col].astype(str).to_csv(
            out_dir / f"{donor}_celltypes.txt",
            sep="\t",
            index=False,
            header=False,
        )

    print(f"[scaden_multisubject] wrote {out_dir} (donors={len(unique_donors)})")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--split_dir", required=True, type=Path)
    ap.add_argument("--big_h5ad", required=True, type=Path)
    ap.add_argument("--condition", required=True, choices=["managed", "normal", "combined20", "combined40"])
    ap.add_argument("--cell_list_col", default="index")
    ap.add_argument("--cell_type_col", default="author_cell_type")
    ap.add_argument("--donor_col", default="donor_id")
    args = ap.parse_args()

    split_dir = args.split_dir

    cell_csv = split_dir / "truth" / "cell_lists" / f"lupus_{args.condition}_ref_cells.csv"
    if not cell_csv.exists():
        raise FileNotFoundError(cell_csv)

    # Output dirs
    sc_root = split_dir / "inputs" / "SC"
    out_ref = sc_root / "reference_txt" / f"{args.condition}_reference.txt"
    out_h5ad = sc_root / "h5ad" / f"{args.condition}_ref.h5ad"
    out_h5ad_raw = sc_root / "h5ad_raw" / f"{args.condition}_ref.h5ad"
    out_scaden_dir = sc_root / "scaden_multisubject" / args.condition

    # Load data
    print(f"Split: {split_dir.name} | condition: {args.condition}")
    print(f"Reading: {args.big_h5ad}")
    adata = sc.read_h5ad(args.big_h5ad)

    # Subset to selected cells
    selected = load_cell_ids(cell_csv, col=args.cell_list_col)
    mask = adata.obs_names.isin(selected)
    if int(mask.sum()) == 0:
        raise ValueError(f"No matched cells for {args.condition} using {cell_csv}")

    ad_sub = adata[mask].copy()

    # Write outputs
    write_reference_txt(ad_sub, out_ref, cell_type_col=args.cell_type_col)
    write_h5ad_files(ad_sub, out_h5ad, out_h5ad_raw)
    write_scaden_multisubject(ad_sub, out_scaden_dir, donor_col=args.donor_col, cell_type_col=args.cell_type_col)

    print("Done.")


if __name__ == "__main__":
    main()
