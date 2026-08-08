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

method_colors <- RColorBrewer::brewer.pal(7, "Set1")
reference_folders <- c("managed", "normal", "combined20", "combined40")
celltype_levels <- c("B", "cDC", "cM", "ncM", "NK", "pDC", "Prolif", "T4", "T8")
method_levels <- c("CSx S", "CSx NS", "MuSiC", "BLADE",
                   "InstaPrism", "DISSECT", "Scaden")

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

save_publication_plot <- function(plot, filename_base, width, height) {
  ggsave(file.path(output_dir, paste0(filename_base, ".pdf")),
         plot, width = width, height = height)
  ggsave(file.path(output_dir, paste0(filename_base, ".png")),
         plot, bg = "white", dpi = 300, width = width, height = height)
}

load_truth <- function(rescale_to_one = FALSE) {
  truth <- read_excel(
    file.path(project_root, "data", "flowcytometry", "celltypes_for_yifan.xlsx"),
    sheet = "V1"
  ) %>%
    as.data.frame() %>%
    column_to_rownames("Sample Name") %>%
    select(-TOTAL) / 100

  if (rescale_to_one) {
    truth <- sweep(truth, 1, rowSums(truth), "/")
  }

  truth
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

load_real_bulk_results <- function(rescale_truth = FALSE) {
  truth_frac <- load_truth(rescale_truth)

  bind_rows(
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
      CellType = factor(CellType, levels = celltype_levels),
      Method = factor(Method, levels = method_levels)
    )
}

calc_rmse_by_patient <- function(results) {
  results %>%
    group_by(PatientID, Match, Method) %>%
    summarise(
      RMSE = sqrt(mean((Proportion - Truth)^2, na.rm = TRUE)),
      .groups = "drop"
    )
}

plot_shared_rmse <- function(rmse_by_patient_all) {
  ggplot(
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
}

plot_free_rmse <- function(rmse_by_patient_all) {
  ggplot(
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
}

plot_rmse_by_match <- function(rmse_by_patient_all) {
  ggplot(
    rmse_by_patient_all,
    aes(x = Method, y = RMSE, fill = Method)
  ) +
    geom_boxplot(outlier.shape = NA, width = 0.7) +
    geom_jitter(width = 0.15, size = 1, alpha = 0.7) +
    facet_grid(~ Match) +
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
}

plot_heatmap <- function(results, metric = c("pearson", "ccc")) {
  metric <- match.arg(metric)
  metric_results <- results %>%
    group_by(Method, Match, CellType) %>%
    summarise(
      n = sum(complete.cases(Truth, Proportion)),
      value = if (metric == "pearson") {
        safe_cor(Truth, Proportion)
      } else {
        safe_ccc(Truth, Proportion)
      },
      .groups = "drop"
    )

  legend_title <- if (metric == "pearson") "Pearson Correlation" else "Lin's CCC"

  ggplot(
    metric_results,
    aes(x = CellType, y = Match, fill = value)
  ) +
    geom_tile() +
    geom_text(aes(label = sprintf("%.2f", value)), size = 3) +
    facet_grid(Method ~ .) +
    scale_fill_gradient2(
      limits = c(-0.75, 1.0),
      midpoint = 0.125,
      name = legend_title,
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
}

plot_real_bulk_scatter <- function(results, reference_level) {
  df_ref <- results %>% filter(Reference == reference_level)
  metrics_ref <- df_ref %>%
    group_by(Reference, Method, CellType) %>%
    summarize(
      RMSE = sqrt(mean((Proportion - Truth)^2, na.rm = TRUE)),
      CCC = safe_ccc(Truth, Proportion),
      .groups = "drop"
    ) %>%
    mutate(
      Truth = Inf,
      Proportion = Inf,
      label = paste0(
        "RMSE: ", sprintf("%.2f", RMSE), "\n",
        "CCC: ", ifelse(is.na(CCC), "NA", sprintf("%.2f", CCC))
      )
    )

  ggplot(df_ref, aes(Truth, Proportion)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                color = "red", alpha = 0.5) +
    geom_point(size = 1, alpha = 0.8) +
    geom_text(
      data = metrics_ref,
      aes(x = Truth, y = Proportion, label = label),
      hjust = 1.05,
      vjust = 1.05,
      size = 2.3,
      inherit.aes = FALSE
    ) +
    facet_grid(CellType ~ Method, scales = "free") +
    labs(
      x = "true fraction",
      y = "estimated",
      title = paste0(
        "Estimates vs truth by CellType x Method (Reference: ",
        reference_level,
        ")"
      )
    ) +
    theme_bw(base_size = 11) +
    theme(
      strip.text = element_text(face = "bold"),
      panel.grid.minor = element_blank()
    )
}

standard_results <- load_real_bulk_results(rescale_truth = FALSE)
standard_rmse <- calc_rmse_by_patient(standard_results)

save_publication_plot(
  plot_shared_rmse(standard_rmse),
  "F5_RealBulk_RMSE_Boxplots",
  width = 8,
  height = 3
)
save_publication_plot(
  plot_free_rmse(standard_rmse),
  "F6_RealBulk_RMSE_Boxplots_byMethod",
  width = 8,
  height = 3
)
save_publication_plot(
  plot_heatmap(standard_results, "pearson"),
  "F7_RealBulk_Pearson_Heatmap",
  width = 8,
  height = 6
)
save_publication_plot(
  plot_heatmap(standard_results, "ccc"),
  "FS2_RealBulk_LinsCCC_Heatmap",
  width = 8,
  height = 6
)

scatter_outputs <- tibble::tribble(
  ~reference, ~filename_base,
  "Normal", "FS12_RealBulk_Scatterplot_Normal_Ref",
  "Managed", "FS13_RealBulk_Scatterplot_Lupus_Ref",
  "Combined 20", "FS14_RealBulk_Scatterplot_Combined20_Ref",
  "Combined 40", "FS15_RealBulk_Scatterplot_Combined40_Ref"
)

for (i in seq_len(nrow(scatter_outputs))) {
  save_publication_plot(
    plot_real_bulk_scatter(
      standard_results,
      scatter_outputs$reference[[i]]
    ),
    scatter_outputs$filename_base[[i]],
    width = 16,
    height = 9
  )
}

scaled_results <- load_real_bulk_results(rescale_truth = TRUE)
scaled_rmse <- calc_rmse_by_patient(scaled_results)

save_publication_plot(
  plot_rmse_by_match(scaled_rmse),
  "FS16_RealBulk_RMSE_Boxplots",
  width = 8,
  height = 3
)
save_publication_plot(
  plot_free_rmse(scaled_rmse),
  "FS17_RealBulk_RMSE_Boxplots_byMethod",
  width = 8,
  height = 3
)
save_publication_plot(
  plot_heatmap(scaled_results, "pearson"),
  "FS18_RealBulk_Pearson_Heatmap",
  width = 8,
  height = 6
)
save_publication_plot(
  plot_heatmap(scaled_results, "ccc"),
  "FS19_RealBulk_LinsCCC_Heatmap",
  width = 8,
  height = 6
)
