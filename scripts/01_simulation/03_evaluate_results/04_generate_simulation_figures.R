library(dplyr)
library(ggplot2)
library(ggh4x)
library(RColorBrewer)

project_root <- Sys.getenv("PROJECT_ROOT")
if (!nzchar(project_root)) stop("Set PROJECT_ROOT before running this script.")

summary_dir <- Sys.getenv("SIMULATION_SUMMARY_DIR")
if (!nzchar(summary_dir)) {
  summary_dir <- file.path(project_root, "results_splits", "Summary")
}

output_dir <- Sys.getenv("FIGURE_OUTPUT_DIR")
if (!nzchar(output_dir)) output_dir <- summary_dir
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

read_required_rds <- function(filename) {
  path <- file.path(summary_dir, filename)
  if (!file.exists(path)) {
    stop(
      "Missing required summary file: ", path, "\n",
      "Run scripts/01_simulation/03_evaluate_results/03_summarize_simulation_metrics.R ",
      "on the machine that has completed results_splits/ outputs, then copy the ",
      "RDS files into SIMULATION_SUMMARY_DIR."
    )
  }
  readRDS(path)
}

median_all_splits <- read_required_rds("median_all_splits.rds")
ccc_all_splits <- read_required_rds("ccc_all_splits.rds")
pearson_all_splits <- read_required_rds("pearson_all_splits.rds")

method_colors <- RColorBrewer::brewer.pal(7, "Set1")

# Figure 2: median RMSE across splits, shared y-axis.
fig2 <- ggplot(
  median_all_splits,
  aes(x = Match, y = Median_RMSE, fill = Method)
) +
  geom_boxplot(outlier.shape = NA, width = 0.7) +
  geom_jitter(width = 0.15, height = 0, size = 1, alpha = 0.7) +
  facet_grid(PatientType ~ Method) +
  labs(x = NULL, y = "Median RMSE") +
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

ggsave(file.path(output_dir, "F2_Median_RMSE_Boxplots.pdf"),
       fig2, width = 8, height = 6)
ggsave(file.path(output_dir, "F2_Median_RMSE_Boxplots.png"),
       fig2, bg = "white", dpi = 300, width = 8, height = 6)

# Figure 3: median RMSE across splits, method-specific y-axis.
fig3 <- ggplot(
  median_all_splits,
  aes(x = Match, y = Median_RMSE, fill = Method)
) +
  geom_boxplot(outlier.shape = NA, width = 0.7) +
  geom_jitter(width = 0.15, height = 0, size = 1, alpha = 0.7) +
  facet_nested(PatientType ~ Method, scales = "free_y", independent = "y") +
  labs(x = NULL, y = "Median RMSE") +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text = element_text(face = "bold"),
    strip.background = element_rect(fill = "grey90", color = "black"),
    panel.border = element_rect(color = "black", fill = NA),
    legend.position = "none"
  ) +
  scale_fill_manual(values = method_colors)

ggsave(file.path(output_dir, "F3_Median_RMSE_Boxplots_byMethod.pdf"),
       fig3, width = 8, height = 6)
ggsave(file.path(output_dir, "F3_Median_RMSE_Boxplots_byMethod.png"),
       fig3, bg = "white", dpi = 300, width = 8, height = 6)

plot_median_heatmap <- function(data,
                                value_col,
                                legend_name,
                                output_stem,
                                min_val = -0.6,
                                max_val = 1.0) {
  plot_data <- data %>%
    group_by(Method, Match, CellType, PatientType) %>%
    summarise(value = median(.data[[value_col]], na.rm = TRUE),
              .groups = "drop")

  p <- ggplot(plot_data, aes(x = CellType, y = Match, fill = value)) +
    geom_tile() +
    geom_text(aes(label = sprintf("%.2f", value)), size = 3) +
    facet_grid(Method ~ PatientType) +
    scale_fill_gradient2(
      limits = c(min_val, max_val),
      midpoint = (min_val + max_val) / 2,
      name = legend_name,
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

  ggsave(file.path(output_dir, paste0(output_stem, ".pdf")),
         p, width = 10, height = 6)
  ggsave(file.path(output_dir, paste0(output_stem, ".png")),
         p, bg = "white", dpi = 300, width = 10, height = 6)
}

plot_median_heatmap(
  ccc_all_splits,
  value_col = "ccc",
  legend_name = "Median Lin's CCC",
  output_stem = "F4_Median_CCC_Heatmap"
)

plot_median_heatmap(
  pearson_all_splits,
  value_col = "Pearson",
  legend_name = "Median Pearson Correlation",
  output_stem = "FS1_Median_Pearson_Heatmap"
)
