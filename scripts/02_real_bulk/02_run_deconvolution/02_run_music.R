#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(MuSiC)
  library(zellkonverter)
  library(SingleCellExperiment)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) {
  stop("Usage: run_music_simple.R <refname>")
}
refname <- args[1]

project_root <- Sys.getenv("PROJECT_ROOT")
if (!nzchar(project_root)) stop("Set PROJECT_ROOT before running this script.")

# Paths
h5ad_file <- file.path(project_root, "data", "lupus", "subsets_raw",
                       paste0(refname, "_ref.h5ad"))
bulk_file <- file.path(project_root, "data", "flowcytometry", "hg19", "salmon_counts_matrix.tsv")
out_dir   <- file.path(project_root, "results", "RealBulk_MuSiC_hg19_salmon_timed", refname)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

message("[MuSiC] Loading single-cell reference: ", h5ad_file)
sce <- readH5AD(h5ad_file)

# Make sure counts assay exists
if (!("counts" %in% names(assays(sce)))) {
  if ("X" %in% names(assays(sce))) {
    assays(sce)$counts <- assays(sce)[["X"]]
  } else {
    stop("No counts assay found in SCE.")
  }
}

# Add columns for MuSiC
colData(sce)$cellType    <- factor(colData(sce)$author_cell_type)
colData(sce)$SubjectName <- factor(colData(sce)$donor_id)

# Load bulk counts
bulk <- read.table(bulk_file, check.names = FALSE, header = TRUE, row.names = 1)

# Intersect genes
common <- intersect(rownames(sce), rownames(bulk))
sce  <- sce[common, ]
bulk <- bulk[common, ]

message("[MuSiC] Running deconvolution for ", refname)
res <- MuSiC::music_prop(
  bulk.mtx = as.matrix(bulk),
  sc.sce   = sce,
  clusters = "cellType",
  samples  = "SubjectName",
  verbose  = TRUE
)

prop <- res$Est.prop.weighted
outfile <- file.path(out_dir, "music_fractions.tsv")
write.table(prop, file = outfile, sep = "\t", quote = FALSE, col.names = NA)
message("[MuSiC] Done. Output written to ", outfile)
