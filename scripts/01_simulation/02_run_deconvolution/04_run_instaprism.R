library(InstaPrism)
library(data.table)

project_root <- Sys.getenv("PROJECT_ROOT")
if (!nzchar(project_root)) stop("Set PROJECT_ROOT before running this script.")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript 04_run_instaprism.R <split_dir> <ref_name>")
}

split_dir <- args[1]
ref_name  <- args[2]

# Paths
input_dir  <- file.path(split_dir, "inputs")
sc_dir     <- file.path(input_dir, "SC", "reference_txt")
bulk_file  <- file.path(sc_dir, "pseudobulk_cpm_counts.txt")  # keep in same folder
result_dir <- file.path(
  project_root, "results_splits",
  basename(split_dir),
  "InstaPrism",
  ref_name
)
dir.create(result_dir, showWarnings = FALSE, recursive = TRUE)

# -----------------------
# Step 1: Bulk CPM input
# -----------------------
bulk_expr <- fread(bulk_file)
bulk_expr <- as.data.frame(bulk_expr)
rownames(bulk_expr) <- bulk_expr[["GeneSymbol"]]
bulk_expr <- bulk_expr[, -1, drop = FALSE]

# -----------------------
# Step 2: SC reference
# -----------------------
sc_file_map <- list(
  managed   = "managed_reference.txt",
  normal    = "normal_reference.txt",
  combined20= "combined20_reference.txt",
  combined40= "combined40_reference.txt"
)
sc_file <- sc_file_map[[ref_name]]
if (is.null(sc_file)) stop("Unknown reference name: ", ref_name)

sc_path <- file.path(sc_dir, sc_file)

scExpr <- fread(sc_path)
cell_types <- colnames(scExpr)[-1]   # header row already cell types

scExpr <- as.data.frame(scExpr)
rownames(scExpr) <- scExpr[["GeneSymbol"]]
scExpr <- scExpr[, -1, drop = FALSE]
colnames(scExpr) <- seq_len(ncol(scExpr))  # InstaPrism doesn't need cell names

# Build ref object
ref_obj <- refPrepare(
  sc_Expr = scExpr,
  cell.type.labels  = cell_types,
  cell.state.labels = cell_types
)

# -----------------------
# Step 3: Run InstaPrism
# -----------------------
set.seed(2025)

pdf(file.path(result_dir, "ConvergenceHeatmap.pdf"), height = 8.5, width = 11)
deconv_res <- InstaPrism(
  bulk_Expr = bulk_expr,
  refPhi_cs = ref_obj,
  verbose = TRUE,
  convergence.plot = TRUE
)
dev.off()

saveRDS(ref_obj,   file.path(result_dir, paste0(ref_name, "_ref.rds")))
saveRDS(deconv_res,file.path(result_dir, paste0(ref_name, "_deconv_res.rds")))

cat("Saved results to: ", result_dir, "\n")
