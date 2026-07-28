#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) {
  stop("Usage: Rscript make_combined40_reference.R /path/to/splitXX")
}
split_dir <- args[1]

ref_dir <- file.path(split_dir, "inputs", "SC", "reference_txt")
f1 <- file.path(ref_dir, "managed_reference.txt")
f2 <- file.path(ref_dir, "normal_reference.txt")
out <- file.path(ref_dir, "combined40_reference.txt")

if (!file.exists(f1)) stop("Missing: ", f1)
if (!file.exists(f2)) stop("Missing: ", f2)

dt1 <- fread(f1, sep = "\t", header = FALSE, data.table = TRUE, showProgress = FALSE)
dt2 <- fread(f2, sep = "\t", header = FALSE, data.table = TRUE, showProgress = FALSE)

if (nrow(dt1) != nrow(dt2)) {
  stop("Row mismatch: ", nrow(dt1), " vs ", nrow(dt2))
}
if (!all(dt1[[1]] == dt2[[1]])) {
  idx <- which(dt1[[1]] != dt2[[1]])[1]
  stop("GeneSymbol mismatch at row ", idx, ": ", dt1[[1]][idx], " vs ", dt2[[1]][idx])
}

# cbind, dropping GeneSymbol col from dt2
dt_out <- cbind(dt1, dt2[, -1, with = FALSE])

fwrite(dt_out, out, sep = "\t", col.names = FALSE, quote = FALSE)
cat("Wrote:", out, "\n")
cat("Dim:", nrow(dt_out), "x", ncol(dt_out), "\n")
