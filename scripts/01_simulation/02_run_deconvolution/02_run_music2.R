args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 3) {
  stop("Usage: Rscript 02_run_music2.R <h5ad_raw_path> <control_csv> <case_csv> <out_rds>")
}

h5ad_path    <- args[1]
control_path <- args[2]
case_path    <- args[3]
out_rds      <- ifelse(length(args) >= 4, args[4], "MuSiC2_est.rds")

# ------------------------------------------------------------------
# 0) Setup
# ------------------------------------------------------------------
library(reticulate)
library(SingleCellExperiment)
library(MuSiC)
library(dplyr)

source("02_music_prop_fixed.R")
source("02_music2_prop_t_statistics_fixed.R")

use_condaenv("toolbox", required = TRUE)
anndata <- import("anndata")

# ------------------------------------------------------------------
# 1) Read h5ad_raw, build SCE
# ------------------------------------------------------------------
adata <- anndata$read_h5ad(h5ad_path)

# In h5ad_raw, adata$X IS raw counts
rawcounts <- py_to_r(adata$X)          # dgRMatrix
counts_mat <- t(rawcounts)             # genes × cells

rownames(counts_mat) <- rownames(py_to_r(adata$var))
colnames(counts_mat) <- rownames(py_to_r(adata$obs))

col_data <- py_to_r(adata$obs)
row_data <- py_to_r(adata$var)

sce <- SingleCellExperiment(
  assays  = list(counts = counts_mat),
  colData = col_data,
  rowData = row_data
)

rm(adata, counts_mat, col_data, row_data)
gc()

# ------------------------------------------------------------------
# 2) Read bulk matrices
# ------------------------------------------------------------------
bulk.control.mtx <- read.csv(control_path, row.names = 1, check.names = FALSE)
bulk.case.mtx    <- read.csv(case_path, row.names = 1, check.names = FALSE)

# Transpose: samples x genes → genes x samples
bulk.control.mtx <- t(as.matrix(bulk.control.mtx))
bulk.case.mtx    <- t(as.matrix(bulk.case.mtx))

# ------------------------------------------------------------------
# 3) Run MuSiC2
# ------------------------------------------------------------------
set.seed(123)
start_time <- Sys.time()

est <- music2_prop_t_statistics(
  bulk.control.mtx = bulk.control.mtx,
  bulk.case.mtx    = bulk.case.mtx,
  sc.sce           = sce,
  clusters         = "author_cell_type",
  samples          = "donor_id",
  select.ct        = levels(sce$author_cell_type),
  n_resample       = 20,
  sample_prop      = 0.5,
  cutoff_c         = 0.05,
  cutoff_r         = 0.01
)

end_time <- Sys.time()
cat("Pure MuSiC2 time: ", as.character(end_time - start_time), "\n")

# ------------------------------------------------------------------
# 4) Save
# ------------------------------------------------------------------
dir.create(dirname(out_rds), recursive = TRUE, showWarnings = FALSE)
saveRDS(est, file = out_rds)
cat("Saved: ", out_rds, "\n")
