import pandas as pd
import scanpy as sc
import os
import scipy
import sys
import shutil

# -------- arguments from Slurm --------
split_id = int(sys.argv[1])          # 1..10
split = f"{split_id:02d}"

BASE_DIR = os.path.join(os.environ["PROJECT_ROOT"], "data")
SPLIT_DIR = f"{BASE_DIR}/lupus_splits/split{split}"
os.chdir(SPLIT_DIR)

print(f"🔄 Processing split {split}")

# Path to the h5ad files
H5AD_DIR = f"{SPLIT_DIR}/inputs/SC/h5ad_raw"

# Load subject ID files for normal and managed only
ref_files = {
    "managed": pd.read_csv("truth/cell_lists/lupus_managed_ref_cells.csv"),
    "normal": pd.read_csv("truth/cell_lists/lupus_normal_ref_cells.csv")
}

# ========================================
# STEP 1: Process normal and managed
# ========================================
for group_name, donor_df in ref_files.items():
    print("=" * 60)
    print(f"Processing {group_name}")
    print("=" * 60)

    # Load the group-specific h5ad file
    h5ad_file = f"{H5AD_DIR}/{group_name}_ref.h5ad"
    print(f"📖 Loading {h5ad_file}...")
    adata = sc.read_h5ad(h5ad_file)
    print(f"   Loaded {adata.n_obs} cells, {adata.n_vars} genes")

    # Create output directory structure: inputs/SC/scaden_multisubject/groupname/
    output_base = f"inputs/SC/scaden_multisubject"
    os.makedirs(output_base, exist_ok=True)
    group_folder = f"{output_base}/{group_name}"
    os.makedirs(group_folder, exist_ok=True)

    for donor_id, donor_cells in donor_df.groupby("donor_id"):
        print(f"  → Processing donor: {donor_id}")

        cell_indices = donor_cells["index"].tolist()
        print(f"    Number of cells: {len(cell_indices)}")

        donor_adata = adata[cell_indices].copy()

        # Get counts - use .X directly (not .raw.X)
        X = donor_adata.X
        if scipy.sparse.issparse(X):
            X = X.toarray()

        counts_df = pd.DataFrame(
            X,
            columns=donor_adata.var_names
        )

        # IMPORTANT: reset index ONCE
        counts_df.reset_index(drop=True, inplace=True)

        # integers for SCADEN
        counts_df = counts_df.astype(int)

        # Write counts (ONE unnamed index column)
        counts_df.to_csv(
            f"{group_folder}/{donor_id}_counts.txt",
            sep="\t",
            index=True,
            index_label=""   # <-- correct blank header
        )

        # Cell types (no index)
        celltypes_df = pd.DataFrame({
            "Celltype": donor_cells["author_cell_type"].values
        })
        celltypes_df.to_csv(
            f"{group_folder}/{donor_id}_celltypes.txt",
            sep="\t",
            index=False
        )

print("\n" + "=" * 60)
print("STEP 1 COMPLETE: normal and managed processed")
print("=" * 60 + "\n")

# ========================================
# STEP 2: Create combined20 by copying
# ========================================
print("=" * 60)
print("Creating combined20")
print("=" * 60)

output_base = "inputs/SC/scaden_multisubject"
combined20_folder = f"{output_base}/combined20"
os.makedirs(combined20_folder, exist_ok=True)

# Load the subject list for combined20
combined20_subjects = pd.read_csv(
    "truth/subject_lists/combined20_ref_subjects.csv",
    header=None
)[0].tolist()

print(f"Combined20 subjects ({len(combined20_subjects)}): {combined20_subjects}")

# Copy files from normal and managed
for subject_id in combined20_subjects:
    subject_id = str(subject_id).strip()

    # Check in managed folder first
    managed_counts = f"{output_base}/managed/{subject_id}_counts.txt"
    managed_celltypes = f"{output_base}/managed/{subject_id}_celltypes.txt"

    # Check in normal folder
    normal_counts = f"{output_base}/normal/{subject_id}_counts.txt"
    normal_celltypes = f"{output_base}/normal/{subject_id}_celltypes.txt"

    if os.path.exists(managed_counts):
        print(f"  → Copying {subject_id} from managed")
        shutil.copy2(managed_counts, f"{combined20_folder}/{subject_id}_counts.txt")
        shutil.copy2(managed_celltypes, f"{combined20_folder}/{subject_id}_celltypes.txt")
    elif os.path.exists(normal_counts):
        print(f"  → Copying {subject_id} from normal")
        shutil.copy2(normal_counts, f"{combined20_folder}/{subject_id}_counts.txt")
        shutil.copy2(normal_celltypes, f"{combined20_folder}/{subject_id}_celltypes.txt")
    else:
        print(f"  ⚠️  WARNING: {subject_id} not found in managed or normal!")

print("\n" + "=" * 60)
print("STEP 2 COMPLETE: combined20 created")
print("=" * 60 + "\n")

# ========================================
# STEP 3: Create combined40 by copying
# ========================================
print("=" * 60)
print("Creating combined40")
print("=" * 60)

combined40_folder = f"{output_base}/combined40"
os.makedirs(combined40_folder, exist_ok=True)

# Load the subject list for combined40
combined40_subjects = pd.read_csv(
    "truth/subject_lists/combined40_ref_subjects.csv",
    header=None
)[0].tolist()

print(f"Combined40 subjects ({len(combined40_subjects)}): {combined40_subjects[:5]}... (showing first 5)")

# Copy files from normal and managed
for subject_id in combined40_subjects:
    subject_id = str(subject_id).strip()

    # Check in managed folder first
    managed_counts = f"{output_base}/managed/{subject_id}_counts.txt"
    managed_celltypes = f"{output_base}/managed/{subject_id}_celltypes.txt"

    # Check in normal folder
    normal_counts = f"{output_base}/normal/{subject_id}_counts.txt"
    normal_celltypes = f"{output_base}/normal/{subject_id}_celltypes.txt"

    if os.path.exists(managed_counts):
        print(f"  → Copying {subject_id} from managed")
        shutil.copy2(managed_counts, f"{combined40_folder}/{subject_id}_counts.txt")
        shutil.copy2(managed_celltypes, f"{combined40_folder}/{subject_id}_celltypes.txt")
    elif os.path.exists(normal_counts):
        print(f"  → Copying {subject_id} from normal")
        shutil.copy2(normal_counts, f"{combined40_folder}/{subject_id}_counts.txt")
        shutil.copy2(normal_celltypes, f"{combined40_folder}/{subject_id}_celltypes.txt")
    else:
        print(f"  ⚠️  WARNING: {subject_id} not found in managed or normal!")

print("\n" + "=" * 60)
print("STEP 3 COMPLETE: combined40 created")
print("=" * 60 + "\n")

print(f"✅ Finished split {split}")
print(f"✅ All 4 groups created: normal, managed, combined20, combined40")
