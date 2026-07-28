library(InstaPrism)
library(data.table)

# Parse command-line argument
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Please provide the reference name: managed, normal, combined20, or combined40")
}
ref_name <- args[1]

# File paths
data_dir <- "../../data/flowcytometry/hg19"
result_dir <- file.path("../../results/RealBulk_InstaPrism_hg19_salmon_timed", ref_name)
dir.create(result_dir, showWarnings = FALSE, recursive = TRUE)

# Step 1: Prepare the bulk input ----------
# We need CPM data
bulk_expr <- read.table(file.path(data_dir, "salmon_counts_cpm.tsv"), check.names = F)

# Check whether this is ture CPM
# colSums(bulk_expr)
# All 1000000.0

# Step 2: Prepare the reference ----------

# scRNA-seq reference
sc_file_map <- list(
  managed = "managed_reference.txt",
  normal = "normal_reference.txt",
  combined20 = "combined_reference_20.txt",
  combined40 = "combined_reference_40.txt"
)
sc_file <- sc_file_map[[ref_name]]
if (is.null(sc_file)) stop("Unknown reference name")

# We need gene by cell raw counts
# Take managed as an example
scExpr <- fread(file.path(data_dir, sc_file))
cell_types <- colnames(scExpr)[-1]
scExpr <- as.data.frame(scExpr)
rownames(scExpr) <- scExpr[["GeneSymbol"]]
scExpr <- scExpr[, -1]
colnames(scExpr) <- 1:ncol(scExpr)

# Create reference object
ref_obj <- refPrepare(sc_Expr = scExpr,
		      cell.type.labels = cell_types,
		      cell.state.labels = cell_types)

# Step 3: Deconvolution with InstaPrism ----------
set.seed(2025)
pdf(file.path(result_dir, "ConvergenceHeatmap.pdf"), height = 8.5, width = 11)
deconv_res <- InstaPrism(bulk_Expr = bulk_expr, refPhi_cs = ref_obj,
			verbose = T, convergence.plot = T)
dev.off()

saveRDS(ref_obj, file.path(result_dir, paste0(ref_name, "_ref.rds")))
saveRDS(deconv_res, file.path(result_dir, paste0(ref_name, "_deconv_res.rds")))
