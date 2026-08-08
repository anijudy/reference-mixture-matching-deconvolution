library(dplyr)
library(tidyr)
library(tibble)
library(readxl)
library(ggplot2)
library(ggh4x)
library(DescTools)
library(RColorBrewer)

project_root <- Sys.getenv("PROJECT_ROOT")
if (!nzchar(project_root)) stop("Set PROJECT_ROOT before running this script.")

output_dir <- Sys.getenv("FIGURE_OUTPUT_DIR")
if (!nzchar(output_dir)) {
  output_dir <- file.path(project_root, "results", "Publication_Figures")
}
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

read_csx <- function(path) {
  read.table(path, header = TRUE) %>%
    column_to_rownames("Mixture") %>%
    select(1:9)
}

read_table_matrix <- function(path) {
  read.table(path, header = TRUE)
}

read_blade <- function(path) {
  read.csv(path, header = TRUE, row.names = 1)
}

read_instaprism <- function(path) {
  res <- readRDS(path)
  t(res@Post.ini.ct@theta)
}

safe_cor <- function(x, y) {
  ok <- complete.cases(x, y)
  if (sum(ok) <= 1 || sd(x[ok]) == 0 || sd(y[ok]) == 0) return(NA_real_)
  cor(x[ok], y[ok])
}

safe_ccc <- function(x, y) {
  ok <- complete.cases(x, y)
  if (sum(ok) <= 1 || sd(x[ok]) == 0 || sd(y[ok]) == 0) return(NA_real_)
  tryCatch(CCC(x[ok], y[ok])$rho.c$est, error = function(e) NA_real_)
}

read_method_results <- function(result_dir,
                                folders,
                                filename,
                                reader,
                                method,
                                reference_cleanup = identity) {
  lapply(folders, function(folder) {
    reader(file.path(result_dir, folder, filename(folder))) %>%
      as.data.frame() %>%
      rownames_to_column("PatientID") %>%
      mutate(
        Reference = reference_cleanup(folder),
        Method = method
      ) %>%
      pivot_longer(
        cols = -c(PatientID, Reference, Method),
        names_to = "CellType",
        values_to = "Proportion"
      )
  }) %>%
    bind_rows()
}

truth_frac <- read_excel(
  file.path(project_root, "data", "flowcytometry", "celltypes_for_yifan.xlsx"),
  sheet = "V1"
) %>%
  as.data.frame() %>%
  column_to_rownames("Sample Name") %>%
  select(-TOTAL) / 100

reference_folders <- c("managed", "normal", "combined20", "combined40")

combined_all <- bind_rows(
  read_method_results(
    file.path(project_root, "results", "RealBulk_CSx_hg19_salmon"),
    c("Managed_S", "Normal_S", "Combined20_S", "Combined40_S"),
    function(folder) "CIBERSORTx_Adjusted.txt",
    read_csx,
    "CSx S",
    function(folder) sub("_S$", "", folder)
  ),
  read_method_results(
    file.path(project_root, "results", "RealBulk_CSx_hg19_salmon"),
    c("Managed_NS", "Normal_NS", "Combined20_NS", "Combined40_NS"),
    function(folder) "CIBERSORTx_Results.txt",
    read_csx,
    "CSx NS",
    function(folder) sub("_NS$", "", folder)
  ),
  read_method_results(
    file.path(project_root, "results", "RealBulk_MuSiC_hg19_salmon"),
    reference_folders,
    function(folder) "music_fractions.tsv",
    read_table_matrix,
    "MuSiC"
  ),
  read_method_results(
    file.path(project_root, "results", "RealBulk_BLADE_hg19_salmon"),
    reference_folders,
    function(folder) "fractions.csv",
    read_blade,
    "BLADE"
  ),
  read_method_results(
    file.path(project_root, "results", "RealBulk_InstaPrism_hg19_salmon"),
    reference_folders,
    function(folder) paste0(folder, "_deconv_res.rds"),
    read_instaprism,
    "InstaPrism"
  ),
  read_method_results(
    file.path(project_root, "results", "RealBulk_DISSECT_hg19_salmon"),
    reference_folders,
    function(folder) "dissect_fractions.txt",
    read_table_matrix,
    "DISSECT"
  ),
  read_method_results(
    file.path(project_root, "results", "RealBulk_Scaden_hg19_salmon"),
    reference_folders,
    function(folder) "scaden_predictions.txt",
    read_table_matrix,
    "Scaden"
  )
) %>%
  rowwise() %>%
  mutate(Truth = truth_frac[PatientID, CellType]) %>%
  ungroup() %>%
  mutate(
    Reference = tolower(Reference),
    Reference = dplyr::recode(
      Reference,
      "managed" = "Managed",
      "normal" = "Normal",
      "combined20" = "Combined 20",
      "combined40" = "Combined 40"
    ),
    Reference = factor(
      Reference,
      levels = c("Normal", "Managed", "Combined 20", "Combined 40")
    ),
    Match = case_when(
      Reference == "Normal" ~ "Match",
      Reference == "Managed" ~ "Mismatch",
      TRUE ~ as.character(Reference)
    ),
    Match = factor(
      Match,
      levels = c("Match", "Mismatch", "Combined 20", "Combined 40")
    ),
    Method = factor(
      Method,
      levels = c("CSx S", "CSx NS", "MuSiC", "BLADE",
                 "InstaPrism", "DISSECT", "Scaden")
    )
  )

rmse_by_patient_all <- combined_all %>%
  group_by(PatientID, Match, Method) %>%
  summarise(
    RMSE = sqrt(mean((Proportion - Truth)^2, na.rm = TRUE)),
    .groups = "drop"
  )

method_colors <- RColorBrewer::brewer.pal(7, "Set1")

shared_rmse <- ggplot(
  rmse_by_patient_all,
  aes(x = Match, y = RMSE, fill = Method)
) +
  geom_boxplot(outlier.shape = NA, width = 0.7) +
  geom_jitter(width = 0.15, height = 0, size = 1, alpha = 0.7) +
  facet_grid(~ Method) +
  labs(x = NULL, y = "RMSE") +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text = element_text(face = "bold"),
    panel.spacing = unit(1.2, "lines"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
    strip.background = element_rect(fill = "grey90", color = "black"),
    legend.position = "none"
  ) +
  scale_fill_manual(values = method_colors)

ggsave(file.path(output_dir, "F5_RealBulk_RMSE_Boxplots.pdf"),
       shared_rmse, width = 8, height = 3)
ggsave(file.path(output_dir, "F5_RealBulk_RMSE_Boxplots.png"),
       shared_rmse, bg = "white", dpi = 300, width = 8, height = 3)

free_rmse <- ggplot(
  rmse_by_patient_all,
  aes(x = Match, y = RMSE, fill = Method)
) +
  geom_boxplot(outlier.shape = NA, width = 0.7) +
  geom_jitter(width = 0.15, height = 0, size = 1, alpha = 0.7) +
  facet_nested(~ Method, scales = "free_y", independent = "y") +
  labs(x = NULL, y = "RMSE") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.background = element_rect(fill = "grey90", color = "black"),
    panel.border = element_rect(color = "black", fill = NA),
    legend.position = "none"
  ) +
  scale_fill_manual(values = method_colors)

ggsave(file.path(output_dir, "F6_RealBulk_RMSE_Boxplots_byMethod.pdf"),
       free_rmse, width = 8, height = 3)
ggsave(file.path(output_dir, "F6_RealBulk_RMSE_Boxplots_byMethod.png"),
       free_rmse, bg = "white", dpi = 300, width = 8, height = 3)

correlation_results <- combined_all %>%
  group_by(Method, Match, CellType) %>%
  summarise(
    n = sum(complete.cases(Truth, Proportion)),
    r = safe_cor(Truth, Proportion),
    .groups = "drop"
  )

pearson_heatmap <- ggplot(
  correlation_results,
  aes(x = CellType, y = Match, fill = r)
) +
  geom_tile() +
  geom_text(aes(label = sprintf("%.2f", r)), size = 3) +
  facet_grid(Method ~ .) +
  scale_fill_gradient2(
    limits = c(-0.75, 1.0),
    midpoint = 0.125,
    name = "Pearson Correlation",
    low = "blue",
    mid = "white",
    high = "red"
  ) +
  scale_y_discrete(limits = rev) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 11) +
  theme(
    strip.text = element_text(face = "bold"),
    panel.grid = element_blank()
  )

ggsave(file.path(output_dir, "F7_RealBulk_Pearson_Heatmap.pdf"),
       pearson_heatmap, width = 8, height = 6)
ggsave(file.path(output_dir, "F7_RealBulk_Pearson_Heatmap.png"),
       pearson_heatmap, bg = "white", dpi = 300, width = 8, height = 6)

lin_ccc <- combined_all %>%
  group_by(Method, Match, CellType) %>%
  summarise(
    n = sum(complete.cases(Truth, Proportion)),
    ccc = safe_ccc(Truth, Proportion),
    .groups = "drop"
  )

ccc_heatmap <- ggplot(
  lin_ccc,
  aes(x = CellType, y = Match, fill = ccc)
) +
  geom_tile() +
  geom_text(aes(label = sprintf("%.2f", ccc)), size = 3) +
  facet_grid(Method ~ .) +
  scale_fill_gradient2(
    limits = c(-0.75, 1.0),
    midpoint = 0.125,
    name = "Lin's CCC",
    low = "blue",
    mid = "white",
    high = "red"
  ) +
  scale_y_discrete(limits = rev) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 11) +
  theme(
    strip.text = element_text(face = "bold"),
    panel.grid = element_blank()
  )

ggsave(file.path(output_dir, "FS2_RealBulk_LinsCCC_Heatmap.pdf"),
       ccc_heatmap, width = 8, height = 6)
ggsave(file.path(output_dir, "FS2_RealBulk_LinsCCC_Heatmap.png"),
       ccc_heatmap, bg = "white", dpi = 300, width = 8, height = 6)
