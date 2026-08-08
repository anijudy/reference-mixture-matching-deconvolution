# Reference: 250801_RealData.Rmd Section: Convert to Scaden Input

project_root <- Sys.getenv("PROJECT_ROOT")
if (!nzchar(project_root)) stop("Set PROJECT_ROOT before running this script.")

# Read in data
raw <- read.table(file.path(project_root, "data", "flowcytometry", "hg19",
                            "salmon_counts_matrix.tsv"),
                  check.names = F)
dim(raw)
# 32738    12

# Drop genes with 0 counts across all samples
keep <- rowSums(raw) > 0
sum(keep)
# 21906
raw <- raw[keep, ]
dim(raw)
# 21906    12

# Since we've trained the models already, we want the mixture genes
# to match those in the training data.

# Since the simulated mixture was constructed based on the sc-data,
# the simulated mixture and the reference dataset share the same genes.

# Read in the simulated mixture
lupus_mix <- read.table(file.path(project_root, "data", "lupus",
                                  "mixture_scaden.txt"))
dim(lupus_mix)
# 30867    80

# Check the common genes
common_genes <- intersect(rownames(lupus_mix), rownames(raw))
length(common_genes)
# 20912

is_ensg <- function(x) grepl("^ENSG\\d+(\\.\\d+)?$", x)
table(raw_id = is_ensg(rownames(raw)))
# raw_id
# TRUE
# 21906
table(mix_id = is_ensg(rownames(lupus_mix)))
# mix_id
# TRUE
# 30867

# Check the genes that are present in the real bulk but not in simulated bulk
real_only <- setdiff(rownames(raw), rownames(lupus_mix))
length(real_only)
# 994

head(real_only)
# "ENSG00000005955" "ENSG00000006074" "ENSG00000006075"
# "ENSG00000006114" "ENSG00000017373" "ENSG00000017621"



# Check the genes that are present in the simulated bulk but not in the real bulk
simulated_only <- setdiff(rownames(lupus_mix), rownames(raw))
length(simulated_only)
# 9955

head(simulated_only)
# "ENSG00000243485" "ENSG00000237613" "ENSG00000186092"
# "ENSG00000239906" "ENSG00000235146" "ENSG00000272438"


# We will keep the common genes and add 0s to the simulated only genes.

# Create a zero-filled matrix for missing genes
zero_mat <- matrix(
  0,
  nrow = length(simulated_only),
  ncol = ncol(raw),
  dimnames = list(simulated_only, colnames(raw))
)

# Add missing genes to lupus_mix
raw_filled <- rbind(raw, zero_mat)

# Reorder rows to match the training gene order
raw_filled <- raw_filled[rownames(lupus_mix), ]
dim(raw_filled)
# 30867    12

write.table(
  raw_filled,
  file = file.path(project_root, "data", "flowcytometry", "hg19",
                   "salmon_counts_matrix_scaden.tsv"),
  sep = "\t",
  quote = FALSE,
  col.names = NA
)
