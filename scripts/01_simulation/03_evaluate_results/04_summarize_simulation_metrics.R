# Main Script – Per Split + Store All Data

# Load Libraries ----------
library(dplyr)
library(ggh4x)

project_root <- Sys.getenv("PROJECT_ROOT")
if (!nzchar(project_root)) stop("Set PROJECT_ROOT before running this script.")

source("02_simulation_helpers.R")


# Output Directory ----------
summary_dir <- file.path(project_root, "results_splits", "Summary")

if (!dir.exists(summary_dir)) {
  dir.create(summary_dir, recursive = TRUE)
}


# Define Splits ----------
split_ids <- sprintf("split%02d", 1:10)


# Storage Lists ----------
all_rmse   <- list()
all_median <- list()
all_ccc    <- list()
all_pearson <- list()


# Loop Through Splits ----------
for (split_id in split_ids) {

  message("Processing ", split_id, " ...")


  # Read in Truth for a Given Split ----------
  truth_obj <- read_truth_split(split_id)


  # Read in Results for a Given Split ----------
  combined_all <- read_results_split(split_id)


  # Process Data Frame ----------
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


  # Generate Per-Split Figures ----------

  ## Figure 2 Median RMSE ----------
  ggsave(
    filename = file.path(summary_dir,
                         paste0(split_id,
                                "_F2_Median_RMSE.pdf")),
    plot = plot_median_rmse(median_rmse),
    width = 10,
    height = 6
  )


  ## Figure 3 RMSE Boxplot ----------
  ggsave(
    filename = file.path(summary_dir,
                         paste0(split_id,
                                "_F3_RMSE_Boxplot.pdf")),
    plot = plot_rmse_two_panels(rmse_by_patient_all),
    width = 15,
    height = 12
  )


  ## Figure 4 Lin's CCC Heatmap ----------
  ggsave(
    filename = file.path(summary_dir,
                         paste0(split_id,
                                "_F4_CCC.pdf")),
    plot = plot_correlation_heatmap(
      lin_ccc,
      metric_col = "ccc",
      min_val = -0.6,
      max_val = 1.0,
      metric_name = "Lin's CCC"
    ),
    width = 12,
    height = 8
  )

  # Figure 5 Pearson's Correlation Heatmap ----------
  ggsave(
    filename = file.path(summary_dir,
                         paste0(split_id,
                                "_F5_Pearson.pdf")),
    plot = plot_correlation_heatmap(
      pearson_cor,
      metric_col = "Pearson",
      min_val = -0.6,
      max_val = 1,
      metric_name = "Pearson Correlation"
    ),
    width = 12,
    height = 8
  )


  # Store Data Frames ----------

  ## RMSE ----------
  all_rmse[[split_id]] <- rmse_by_patient_all %>%
    mutate(Split = split_id)

  ## Median RMSE ----------
  all_median[[split_id]] <- median_rmse %>%
    mutate(Split = split_id)

  ## Pearson Correlation ----------
  all_pearson[[split_id]] <- pearson_cor %>%
    mutate(Split = split_id)

  ## Lin's CCC ----------
  all_ccc[[split_id]] <- lin_ccc %>%
    mutate(Split = split_id)


  message(split_id, " completed.")
}

# Unfinished jobs:
# 1, 3, 4, 7, 8, 9, 10

# Combine Across Splits ----------
rmse_all_splits   <- bind_rows(all_rmse)
median_all_splits <- bind_rows(all_median)
ccc_all_splits    <- bind_rows(all_ccc)
pearson_all_splits <- bind_rows(all_pearson)


# Save Combined Objects ----------
saveRDS(rmse_all_splits,
        file.path(summary_dir, "rmse_all_splits.rds"))

saveRDS(median_all_splits,
        file.path(summary_dir, "median_all_splits.rds"))

saveRDS(ccc_all_splits,
        file.path(summary_dir, "ccc_all_splits.rds"))

saveRDS(pearson_all_splits,
        file.path(summary_dir, "pearson_all_splits.rds"))

message("All splits processed and stored successfully.")

# Figure 2 Split-Level Median RMSE ----------
p2 <- ggplot(median_all_splits,
             aes(x = Match,
                 y = Median_RMSE,
                 fill = Method)) +

  geom_boxplot(
    outlier.shape = NA,
    width = 0.7
  ) +

  geom_jitter(
    width = 0.15,
    height = 0, # Fixed in png version
    size = 1,
    alpha = 0.7
  ) +

  facet_grid(PatientType ~ Method) +

  labs(
    x = NULL,
    y = "Median RMSE"
  ) +

  theme_minimal(base_size = 12) +

  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text = element_text(face = "bold"),

    # 🔹 Increase space between panels
    panel.spacing = unit(1.2, "lines"),

    # 🔹 Add borders around each panel
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),

    # 🔹 Give facet strips background
    strip.background = element_rect(fill = "grey90", color = "black"),

    legend.position = "none"
  ) +

  scale_fill_manual(
    values = RColorBrewer::brewer.pal(7, "Set1")
  )

ggsave(paste0(summary_dir, "/F2_Median_RMSE_Boxplots.pdf"),
       p2,
       width = 8,
       height = 6)

ggsave(paste0(summary_dir, "/F2_Median_RMSE_Boxplots.png"),
       p2,
       bg = "white", dpi = 300,
       width = 8,
       height = 6)

# Figure 3 Split-Level Median RMSE (by Method) ----------
p3_shared <- ggplot(median_all_splits,
             aes(x = Match,
                 y = Median_RMSE,
                 fill = Method)) +
  geom_boxplot(outlier.shape = NA, width = 0.7) +
  geom_jitter(width = 0.15,
              height = 0, # Fixed in png version
              size = 1, alpha = 0.7) +
  facet_grid(PatientType ~ Method) +
  labs(
    x = NULL,
    y = "Median RMSE"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text = element_text(face = "bold"),

    # 🔹 Increase space between panels
    panel.spacing = unit(1.2, "lines"),

    # 🔹 Add borders around each panel
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),

    # 🔹 Give facet strips background
    strip.background = element_rect(fill = "grey90", color = "black"),

    legend.position = "none"
  ) +

  scale_fill_manual(
    values = RColorBrewer::brewer.pal(7, "Set1")
  )

ggsave(paste0(summary_dir, "/F3_a_Median_RMSE_Boxplots_byMethod.pdf"),
       p3_shared,
       width = 8,
       height = 6)



p3_free <- ggplot(median_all_splits, aes(x = Match, y = Median_RMSE, fill = Method)) +
  geom_boxplot(outlier.shape = NA, width = 0.7) +
  geom_jitter(width = 0.15,
              height = 0, # Fixed in png version
              size = 1, alpha = 0.7) +

  # 🔹 This is the magic function:
  facet_nested(PatientType ~ Method, scales = "free_y", independent = "y") +

  labs(x = NULL, y = "Median RMSE") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.background = element_rect(fill = "grey90", color = "black"),
    panel.border = element_rect(color = "black", fill = NA),
    legend.position = "none"
  ) +
  scale_fill_manual(
    values = RColorBrewer::brewer.pal(7, "Set1")
  )

ggsave(paste0(summary_dir, "/F3_b_Median_RMSE_Boxplots_byMethod.pdf"),
       p3_free,
       width = 8,
       height = 6)

ggsave(paste0(summary_dir, "/F3_b_Median_RMSE_Boxplots_byMethod.png"),
       p3_free,
       bg = "white", dpi = 300,
       width = 8,
       height = 6)


# Figure 4 Median CCC Heatmap ----------
ccc_median_across_splits <- ccc_all_splits %>%
  group_by(Method, Match, CellType, PatientType) %>%
  summarise(ccc = median(ccc, na.rm = TRUE),
            .groups = "drop")
range(ccc_median_across_splits$ccc, na.rm = TRUE)

min_ccc <- -0.6
max_ccc <- 1.0

p4 <- ggplot(ccc_median_across_splits,
             aes(x = CellType,
                 y = Match,
                 fill = ccc)) +

  geom_tile() +

  geom_text(aes(label = sprintf("%.2f", ccc)),
            size = 3) +

  facet_grid(Method ~ PatientType) +

  scale_fill_gradient2(
    limits = c(min_ccc, max_ccc),
    midpoint = (min_ccc + max_ccc) / 2,
    name = "Median Lin's CCC",
    low = "blue",
    mid = "white",
    high = "red"
  ) +
  # 🔹 Reverse the discrete scale limits
  scale_y_discrete(limits = rev) +
  labs(
    x = NULL,
    y = NULL
  ) +

  theme_minimal(base_size = 11) +
  theme(
    strip.text = element_text(face = "bold"),
    panel.grid = element_blank()
  )

ggsave(paste0(summary_dir, "/F4_Median_CCC_Heatmap.pdf"),
       p4, width = 10, height = 6)


# Figure S1 Median Pearson Correlation Heatmap ----------
pearson_median_across_splits <- pearson_all_splits %>%
  group_by(Method, Match, CellType, PatientType) %>%
  summarise(Pearson = median(Pearson, na.rm = TRUE),
            .groups = "drop")
range(pearson_median_across_splits$Pearson, na.rm = TRUE)

min_pearson <- -0.6
max_pearson <- 1.0

p4 <- ggplot(pearson_median_across_splits,
             aes(x = CellType,
                 y = Match,
                 fill = Pearson)) +

  geom_tile() +

  geom_text(aes(label = sprintf("%.2f", Pearson)),
            size = 3) +

  facet_grid(Method ~ PatientType) +

  scale_fill_gradient2(
    limits = c(min_pearson, max_pearson),
    midpoint = (min_pearson + max_pearson) / 2,
    name = "Median Pearson Correlation",
    low = "blue",
    mid = "white",
    high = "red"
  ) +
  # 🔹 Reverse the discrete scale limits
  scale_y_discrete(limits = rev) +
  labs(
    x = NULL,
    y = NULL
  ) +

  theme_minimal(base_size = 11) +
  theme(
    strip.text = element_text(face = "bold"),
    panel.grid = element_blank()
  )

ggsave(paste0(summary_dir, "/FS1_Median_Pearson_Heatmap.pdf"),
       p4, width = 10, height = 6)
