#!/usr/bin/env python3
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import scanpy as sc


def load_cell_ids(csv_path: Path, col: str = "index") -> np.ndarray:
    df = pd.read_csv(csv_path)
    if col not in df.columns:
        raise ValueError(f"Column '{col}' not found in {csv_path}. Found: {list(df.columns)}")
    return df[col].astype(str).values


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--split_dir", required=True, type=Path)
    ap.add_argument("--big_h5ad", required=True, type=Path)
    ap.add_argument("--cell_list_col", default="index")
    args = ap.parse_args()

    split_dir = args.split_dir

    cell_csv = split_dir / "truth" / "cell_lists" / "lupus_combined40_ref_cells.csv"
    if not cell_csv.exists():
        raise FileNotFoundError(cell_csv)

    out_h5ad = split_dir / "inputs" / "SC" / "h5ad" / "combined40_ref.h5ad"
    out_h5ad_raw = split_dir / "inputs" / "SC" / "h5ad_raw" / "combined40_ref.h5ad"
    out_h5ad.parent.mkdir(parents=True, exist_ok=True)
    out_h5ad_raw.parent.mkdir(parents=True, exist_ok=True)

    print(f"Reading big h5ad: {args.big_h5ad}")
    adata = sc.read_h5ad(args.big_h5ad)

    selected = load_cell_ids(cell_csv, col=args.cell_list_col)
    mask = adata.obs_names.isin(selected)
    n = int(mask.sum())
    if n == 0:
        raise ValueError(f"No matched cells using {cell_csv}")

    ad_sub = adata[mask].copy()

    # Write "as-is"
    ad_sub.write(out_h5ad)
    print(f"Wrote: {out_h5ad}")

    # Write "raw" version: X replaced by raw counts (if available)
    if ad_sub.raw is None:
        raise ValueError("ad_sub.raw is None; cannot write h5ad_raw (need raw counts in big h5ad)")

    ad_raw = ad_sub.copy()
    ad_raw.X = ad_raw.raw.X
    ad_raw.raw = None
    ad_raw.write(out_h5ad_raw)
    print(f"Wrote: {out_h5ad_raw}")


if __name__ == "__main__":
    main()
