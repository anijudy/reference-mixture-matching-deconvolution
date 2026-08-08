## ============================================
## 01_create_splits.R
## Merge 01_SubsetData.Rmd + 02_SubsetCells.Rmd
## Generate split01–split10
## ============================================

library(dplyr)

project_root <- Sys.getenv("PROJECT_ROOT")
if (!nzchar(project_root)) stop("Set PROJECT_ROOT before running this script.")

N_SPLITS <- 10
SEEDS   <- 2024 + seq_len(N_SPLITS)

OUT_ROOT <- file.path(project_root, "data", "lupus_splits")
dir.create(OUT_ROOT, recursive = TRUE, showWarnings = FALSE)

## -------------------------
## LOAD SUBJECT METADATA
## -------------------------
sample_info <- read.csv(file.path(project_root, "data", "lupus", "lupus_subset.csv"))

sample_info <- sample_info %>%
  filter(B != 0) %>%
  select(-ends_with("prop"), -Progen, -PB) %>%
  mutate(total_cells = rowSums(select(., B:T8), na.rm = TRUE))

managed_samples <- sample_info %>%
  filter(disease_state == "managed")

normal_samples <- sample_info %>%
  filter(disease_state == "na")

stopifnot(nrow(managed_samples) >= 60)
stopifnot(nrow(normal_samples)  >= 60)

## -------------------------
## LOAD CELL METADATA
## -------------------------
cell_meta <- read.csv(file.path(project_root, "data", "lupus", "cell_metadata.csv"))

cell_meta <- cell_meta %>%
  mutate(age = as.numeric(substr(development_stage, 1, 2))) %>%
  select(
    index, donor_id, Processing_Cohort, disease_state,
    author_cell_type, age
  ) %>%
  filter(!author_cell_type %in% c("Progen", "PB"))

stopifnot(length(unique(cell_meta$index)) == nrow(cell_meta))

## =========================
## SPLIT LOOP
## =========================
for (i in seq_len(N_SPLITS)) {

  split_id <- sprintf("split%02d", i)
  seed     <- SEEDS[i]

  message("====================================")
  message("Running ", split_id, " (seed = ", seed, ")")
  message("====================================")

  set.seed(seed)

  split_dir <- file.path(OUT_ROOT, split_id)

  truth_dir        <- file.path(split_dir, "truth")
  subj_list_dir    <- file.path(truth_dir, "subject_lists")
  subj_info_dir    <- file.path(truth_dir, "subject_info")
  cell_list_dir    <- file.path(truth_dir, "cell_lists")

  dir.create(subj_list_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(subj_info_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(cell_list_dir, recursive = TRUE, showWarnings = FALSE)

  ## --------------------------------
  ## SUBJECT-LEVEL SAMPLING
  ## --------------------------------

  managed_ref_subj <- sample(managed_samples$donor_id, 20)
  managed_mix_subj <- sample(setdiff(managed_samples$donor_id, managed_ref_subj), 40)

  normal_ref_subj <- sample(normal_samples$donor_id, 20)
  normal_mix_subj <- sample(setdiff(normal_samples$donor_id, normal_ref_subj), 40)

  combined20_ref_subj <- c(
    sample(managed_ref_subj, 10),
    sample(normal_ref_subj, 10)
  )

  combined40_ref_subj <- c(managed_ref_subj, normal_ref_subj)

  managed_ref_info <- sample_info %>% filter(donor_id %in% managed_ref_subj)
  managed_mix_info <- sample_info %>% filter(donor_id %in% managed_mix_subj)

  normal_ref_info  <- sample_info %>% filter(donor_id %in% normal_ref_subj)
  normal_mix_info  <- sample_info %>% filter(donor_id %in% normal_mix_subj)

  combined20_ref_info <- sample_info %>% filter(donor_id %in% combined20_ref_subj)
  combined40_ref_info <- sample_info %>% filter(donor_id %in% combined40_ref_subj)

  ## --------------------------------
  ## WRITE SUBJECT LISTS + INFO
  ## --------------------------------

  write.table(managed_ref_subj,
              file.path(subj_list_dir, "managed_ref_subjects.csv"),
              sep = ",", quote = FALSE, row.names = FALSE, col.names = FALSE)
  write.csv(managed_ref_info,
            file.path(subj_info_dir, "managed_ref_info.csv"),
            row.names = FALSE)

  write.table(managed_mix_subj,
              file.path(subj_list_dir, "managed_mix_subjects.csv"),
              sep = ",", quote = FALSE, row.names = FALSE, col.names = FALSE)
  write.csv(managed_mix_info,
            file.path(subj_info_dir, "managed_mix_info.csv"),
            row.names = FALSE)

  write.table(normal_ref_subj,
              file.path(subj_list_dir, "normal_ref_subjects.csv"),
              sep = ",", quote = FALSE, row.names = FALSE, col.names = FALSE)
  write.csv(normal_ref_info,
            file.path(subj_info_dir, "normal_ref_info.csv"),
            row.names = FALSE)

  write.table(normal_mix_subj,
              file.path(subj_list_dir, "normal_mix_subjects.csv"),
              sep = ",", quote = FALSE, row.names = FALSE, col.names = FALSE)
  write.csv(normal_mix_info,
            file.path(subj_info_dir, "normal_mix_info.csv"),
            row.names = FALSE)

  write.table(combined20_ref_subj,
              file.path(subj_list_dir, "combined20_ref_subjects.csv"),
              sep = ",", quote = FALSE, row.names = FALSE, col.names = FALSE)
  write.csv(combined20_ref_info,
            file.path(subj_info_dir, "combined20_ref_info.csv"),
            row.names = FALSE)

  write.table(combined40_ref_subj,
              file.path(subj_list_dir, "combined40_ref_subjects.csv"),
              sep = ",", quote = FALSE, row.names = FALSE, col.names = FALSE)
  write.csv(combined40_ref_info,
            file.path(subj_info_dir, "combined40_ref_info.csv"),
            row.names = FALSE)

  ## --------------------------------
  ## CELL-LEVEL SUBSETTING
  ## --------------------------------

  write.csv(
    cell_meta %>% filter(donor_id %in% managed_ref_subj),
    file.path(cell_list_dir, "lupus_managed_ref_cells.csv"),
    row.names = FALSE
  )

  write.csv(
    cell_meta %>% filter(donor_id %in% managed_mix_subj),
    file.path(cell_list_dir, "lupus_managed_mix_cells.csv"),
    row.names = FALSE
  )

  write.csv(
    cell_meta %>% filter(donor_id %in% normal_ref_subj),
    file.path(cell_list_dir, "lupus_normal_ref_cells.csv"),
    row.names = FALSE
  )

  write.csv(
    cell_meta %>% filter(donor_id %in% normal_mix_subj),
    file.path(cell_list_dir, "lupus_normal_mix_cells.csv"),
    row.names = FALSE
  )

  write.csv(
    cell_meta %>% filter(donor_id %in% combined20_ref_subj),
    file.path(cell_list_dir, "lupus_combined20_ref_cells.csv"),
    row.names = FALSE
  )

  write.csv(
    cell_meta %>% filter(donor_id %in% combined40_ref_subj),
    file.path(cell_list_dir, "lupus_combined40_ref_cells.csv"),
    row.names = FALSE
  )

  ## Optional: save seed for reproducibility
  writeLines(paste0("seed=", seed),
             file.path(split_dir, "split_metadata.txt"))
}

message("All splits completed successfully.")
