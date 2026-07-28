# BLADE needs the same genes in the same order for the signature and bulk.
# We can convert the bulk raw counts used for Scaden to CPM.

library(edgeR)
library(here)

raw <- read.table("../../data/flowcytometry/hg19/salmon_counts_matrix_scaden.tsv",
                  header=TRUE, check.names = F)
dim(raw)
# 30867    12

cpm_mat <- cpm(as.matrix(raw))   # samples in columns

write.table(round(cpm_mat, 4),
            file="../../data/flowcytometry/hg19/salmon_counts_cpm_scaden.tsv",
            sep="\t", quote=FALSE, col.names=NA)
