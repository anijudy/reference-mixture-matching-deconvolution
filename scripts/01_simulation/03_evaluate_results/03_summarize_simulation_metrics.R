library(dplyr)

project_root <- Sys.getenv("PROJECT_ROOT")
if (!nzchar(project_root)) stop("Set PROJECT_ROOT before running this script.")

args <- commandArgs(trailingOnly = FALSE)
script_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(script_arg) == 1) {
  dirname(normalizePath(sub("^--file=", "", script_arg)))
} else {
  getwd()
}

source(file.path(script_dir, "02_simulation_helpers.R"))

summary_dir <- file.path(project_root, "results_splits", "Summary")
dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)
split_ids <- sprintf("split%02d", 1:10)

all_rmse   <- list()
all_median <- list()
all_ccc    <- list()
all_pearson <- list()

for (split_id in split_ids) {

  message("Processing ", split_id, " ...")

  truth_obj <- read_truth_split(split_id)
  combined_all <- read_results_split(split_id)

  results <- process_long_results(
    combined_all,
    truth_obj$truth_frac,
    truth_obj$normal_patients,
    celltypes = c("B","T4","T8","cDC","pDC",
                  "NK","cM","ncM","Prolif")
  )

  rmse_by_patient_all <- results$rmse_by_patient_all
  median_rmse         <- results$median_rmse
  lin_ccc             <- results$lin_ccc
  pearson_cor         <- results$pearson_cor

  all_rmse[[split_id]] <- rmse_by_patient_all %>%
    mutate(Split = split_id)

  all_median[[split_id]] <- median_rmse %>%
    mutate(Split = split_id)

  all_pearson[[split_id]] <- pearson_cor %>%
    mutate(Split = split_id)

  all_ccc[[split_id]] <- lin_ccc %>%
    mutate(Split = split_id)

  message(split_id, " completed.")
}

rmse_all_splits   <- bind_rows(all_rmse)
median_all_splits <- bind_rows(all_median)
ccc_all_splits    <- bind_rows(all_ccc)
pearson_all_splits <- bind_rows(all_pearson)

saveRDS(rmse_all_splits,
        file.path(summary_dir, "rmse_all_splits.rds"))

saveRDS(median_all_splits,
        file.path(summary_dir, "median_all_splits.rds"))

saveRDS(ccc_all_splits,
        file.path(summary_dir, "ccc_all_splits.rds"))

saveRDS(pearson_all_splits,
        file.path(summary_dir, "pearson_all_splits.rds"))

message("Saved simulation summary RDS files to: ", summary_dir)
