# Tests for helper functions

library(dplyr)
library(tibble)
library(tidyr)
library(DescTools)
library(ggplot2)
library(RColorBrewer)
library(patchwork)

project_root <- Sys.getenv("PROJECT_ROOT")
if (!nzchar(project_root)) stop("Set PROJECT_ROOT before running this script.")

# Read in Truth for a Given Split ----------


truth01 <- read_truth_split("split01")

truth_frac01 <- truth01$truth_frac
normal_patients01 <- truth01$normal_patients

dim(truth_frac01)
summary(rowSums(truth_frac01))

# Read in Results for All Methods ----------

## Helper readers ----------

### CSx ----------

csx_NS <- read_csx(file.path(project_root, "results_splits", "split01", "CSx", "Combined20_NS", "CIBERSORTx_Results.txt"))
csx_S <- read_csx(file.path(project_root, "results_splits", "split01", "CSx", "Combined20_S", "CIBERSORTx_Adjusted.txt"))

dim(csx_NS)
dim(csx_S)

colnames(csx_NS)
# [1] "cM"     "T4"     "NK"     "ncM"    "T8"     "B"      "cDC"    "pDC"    "Prolif"
colnames(csx_S)
# [1] "cM"     "T4"     "NK"     "ncM"    "T8"     "B"      "cDC"    "pDC"    "Prolif"

summary(rowSums(csx_NS))

summary(rowSums(csx_S))

### MuSiC2 ----------

music2_test <- read_music2(file.path(project_root, "results_splits", "split01", "MuSiC2", "combined40_est.rds"))
dim(music2_test)

colnames(music2_test)
# [1] "B"      "NK"     "Prolif" "T4"     "T8"     "cDC"    "cM"     "ncM"    "pDC"

summary(rowSums(music2_test))

### Scaden ----------

scaden_test <- read_scaden(file.path(project_root, "results_splits", "split01", "Scaden_MultiSubject", "combined40", "scaden_predictions.txt"))
dim(scaden_test)
colnames(scaden_test)
# [1] "cM"     "T8"     "T4"     "B"      "pDC"    "cDC"    "ncM"    "Prolif" "NK"

summary(rowSums(scaden_test))

### BLADE ----------

blade_test <- read_blade(file.path(project_root, "results_splits", "split01", "BLADE", "normal", "fractions.csv"))
dim(blade_test)
colnames(blade_test)
# [1] "B"      "NK"     "Prolif" "T4"     "T8"     "cDC"    "cM"     "ncM"    "pDC"
summary(rowSums(blade_test))

### InstaPrism ----------

instaprism_test <- read_instaprism(file.path(project_root, "results_splits", "split01", "InstaPrism", "managed", "managed_deconv_res.rds"))

dim(instaprism_test)
colnames(instaprism_test)
# [1] "cM"     "T4"     "B"      "T8"     "ncM"    "NK"     "cDC"    "Prolif" "pDC"

summary(rowSums(instaprism_test))

## Process for All Methods ----------

split01 <- read_results_split("split01")

dim(split01)
# [1] 19440     5
7*80*9*4-80*9
# 19440

# Process Data Frame ----------
# Define cell types
celltypes <- c("B", "T4", "T8", "cDC", "pDC", "NK", "cM", "ncM", "Prolif")

results01 <- process_long_results(split01, truth_frac01,
                                  normal_patients01, celltypes)
rmse_by_patient_all <- results01$rmse_by_patient_all
dim(rmse_by_patient_all)
# 2160 * 6
80*4*7-80
# 2160
median_rmse <- results01$median_rmse
dim(median_rmse)
# 54 * 4
7*4*2-2

lin_ccc <- results01$lin_ccc
dim(lin_ccc)
# 486 * 6
9*2*4*7-9*2

# Function for Plots ----------
p_rmse <- plot_rmse_two_panels(rmse_by_patient_all)
ggsave("F3_RMSE_boxplot.pdf", p_rmse, width = 15, height = 12)

p_ccc  <- plot_ccc_heatmap(lin_ccc)
ggsave("F4_CCC.pdf", p_ccc, width = 12, height = 8)

p_f2   <- plot_median_rmse(median_rmse)
ggsave("F2_linechart.pdf", p_f2, width = 10, height = 6)
