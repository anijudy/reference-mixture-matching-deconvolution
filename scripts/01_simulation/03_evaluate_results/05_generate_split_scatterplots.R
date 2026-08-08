library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(DescTools)
library(patchwork)

project_root <- Sys.getenv("PROJECT_ROOT")
if (!nzchar(project_root)) stop("Set PROJECT_ROOT before running this script.")

split_id <- Sys.getenv("SPLIT_ID")
if (!nzchar(split_id)) split_id <- "split01"

output_dir <- Sys.getenv("FIGURE_OUTPUT_DIR")
if (!nzchar(output_dir)) {
  output_dir <- file.path(project_root, "results_splits", split_id, "Publication_Figures")
}
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

celltype_levels <- c("B", "cDC", "cM", "ncM", "NK", "pDC", "Prolif", "T4", "T8")
method_levels <- c("CSx S", "CSx NS", "MuSiC2", "BLADE", "InstaPrism", "DISSECT", "Scaden")
method_tag_labels <- c(
  "A. CSx S-mode",
  "B. CSx No S-mode",
  "C. MuSiC2",
  "D. BLADE",
  "E. InstaPrism",
  "F. DISSECT",
  "G. Scaden"
)
reference_levels <- c("Normal", "Managed", "Combined 20", "Combined 40")
reference_folders <- c("managed", "normal", "combined20", "combined40")

split_root <- file.path(project_root, "results_splits", split_id)
truth_root <- file.path(project_root, "data", "lupus_splits", split_id, "truth", "subject_info")

required_inputs <- c(
  file.path(truth_root, "managed_mix_info.csv"),
  file.path(truth_root, "normal_mix_info.csv"),
  file.path(split_root, "CSx", "Managed_S", "CIBERSORTx_Adjusted.txt"),
  file.path(split_root, "CSx", "Normal_S", "CIBERSORTx_Adjusted.txt"),
  file.path(split_root, "CSx", "Combined20_S", "CIBERSORTx_Adjusted.txt"),
  file.path(split_root, "CSx", "Combined40_S", "CIBERSORTx_Adjusted.txt"),
  file.path(split_root, "CSx", "Managed_NS", "CIBERSORTx_Results.txt"),
  file.path(split_root, "CSx", "Normal_NS", "CIBERSORTx_Results.txt"),
  file.path(split_root, "CSx", "Combined20_NS", "CIBERSORTx_Results.txt"),
  file.path(split_root, "CSx", "Combined40_NS", "CIBERSORTx_Results.txt"),
  file.path(split_root, "MuSiC2", "managed_est.rds"),
  file.path(split_root, "MuSiC2", "normal_est.rds"),
  file.path(split_root, "MuSiC2", "combined20_est.rds"),
  file.path(split_root, "MuSiC2", "combined40_est.rds"),
  file.path(split_root, "BLADE", reference_folders, "fractions.csv"),
  file.path(split_root, "InstaPrism", reference_folders, paste0(reference_folders, "_deconv_res.rds")),
  file.path(split_root, "DISSECT", reference_folders, "dissect_fractions.txt"),
  file.path(split_root, "Scaden_MultiSubject", reference_folders, "scaden_predictions.txt")
)

missing_inputs <- required_inputs[!file.exists(required_inputs)]
if (length(missing_inputs) > 0) {
  stop(
    paste(
      "Missing inputs for ", split_id, ". Download the completed split outputs and truth files first:\n",
      paste(missing_inputs, collapse = "\n"),
      sep = ""
    ),
    call. = FALSE
  )
}

read_truth <- function(path) {
  read.csv(path, header = TRUE, check.names = FALSE) %>%
    column_to_rownames("donor_id") %>%
    select(all_of(celltype_levels)) %>%
    as.matrix() %>%
    apply(1, function(x) x / sum(x)) %>%
    t()
}

truth_managed_frac <- read_truth(file.path(truth_root, "managed_mix_info.csv"))
truth_normal_frac <- read_truth(file.path(truth_root, "normal_mix_info.csv"))
truth_frac <- rbind(truth_managed_frac, truth_normal_frac)

normal_patients <- rownames(truth_normal_frac)

read_csx <- function(path) {
  read.table(path, header = TRUE, check.names = FALSE) %>%
    column_to_rownames("Mixture") %>%
    select(all_of(celltype_levels))
}

read_music2 <- function(path) {
  res <- readRDS(path)$Est.prop
  rownames(res) <- gsub("\\.", "-", rownames(res))
  rownames(res) <- gsub("^X", "", rownames(res))
  res[, celltype_levels, drop = FALSE]
}

read_table_matrix <- function(path) {
  read.table(path, header = TRUE, check.names = FALSE)[, celltype_levels, drop = FALSE]
}

read_blade <- function(path) {
  read.csv(path, header = TRUE, row.names = 1, check.names = FALSE)[, celltype_levels, drop = FALSE]
}

read_instaprism <- function(path) {
  res <- t(readRDS(path)@Post.ini.ct@theta)
  res[, celltype_levels, drop = FALSE]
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
        cols = all_of(celltype_levels),
        names_to = "CellType",
        values_to = "Proportion"
      )
  }) %>%
    bind_rows()
}

combined_all <- bind_rows(
  read_method_results(
    file.path(split_root, "CSx"),
    c("Managed_S", "Normal_S", "Combined20_S", "Combined40_S"),
    function(folder) "CIBERSORTx_Adjusted.txt",
    read_csx,
    "CSx S",
    function(folder) sub("_S$", "", folder)
  ),
  read_method_results(
    file.path(split_root, "CSx"),
    c("Managed_NS", "Normal_NS", "Combined20_NS", "Combined40_NS"),
    function(folder) "CIBERSORTx_Results.txt",
    read_csx,
    "CSx NS",
    function(folder) sub("_NS$", "", folder)
  ),
  read_method_results(
    file.path(split_root, "MuSiC2"),
    reference_folders,
    function(folder) paste0(folder, "_est.rds"),
    read_music2,
    "MuSiC2"
  ),
  read_method_results(
    file.path(split_root, "BLADE"),
    reference_folders,
    function(folder) "fractions.csv",
    read_blade,
    "BLADE"
  ),
  read_method_results(
    file.path(split_root, "InstaPrism"),
    reference_folders,
    function(folder) paste0(folder, "_deconv_res.rds"),
    read_instaprism,
    "InstaPrism"
  ),
  read_method_results(
    file.path(split_root, "DISSECT"),
    reference_folders,
    function(folder) "dissect_fractions.txt",
    read_table_matrix,
    "DISSECT"
  ),
  read_method_results(
    file.path(split_root, "Scaden_MultiSubject"),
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
    Reference = factor(Reference, levels = reference_levels),
    PatientType = ifelse(PatientID %in% normal_patients, "Normal", "Lupus"),
    PatientType = factor(PatientType, levels = c("Normal", "Lupus")),
    CellType = factor(CellType, levels = celltype_levels),
    Method = factor(Method, levels = method_levels)
  )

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

plot_method_scatter <- function(df, method_level) {
  df_method <- df %>%
    filter(Method == method_level)

  metrics <- df_method %>%
    group_by(CellType) %>%
    summarise(
      RMSE = sqrt(mean((Proportion - Truth)^2, na.rm = TRUE)),
      Cor = safe_cor(Truth, Proportion),
      CCC = safe_ccc(Truth, Proportion),
      .groups = "drop"
    ) %>%
    mutate(
      Truth = Inf,
      Proportion = Inf,
      label = paste0(
        "RMSE: ", sprintf("%.2f", RMSE), "\n",
        "cor: ", ifelse(is.na(Cor), "NA", sprintf("%.2f", Cor)), "\n",
        "CCC: ", ifelse(is.na(CCC), "NA", sprintf("%.2f", CCC))
      )
    )

  ggplot(df_method, aes(Truth, Proportion)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "red", alpha = 0.7) +
    geom_point(size = 0.8, alpha = 0.8) +
    geom_text(
      data = metrics,
      aes(x = Truth, y = Proportion, label = label),
      hjust = 1.04,
      vjust = 1.04,
      size = 2.1,
      inherit.aes = FALSE
    ) +
    facet_grid(~ CellType, scales = "free") +
    labs(x = "true fraction", y = "estimates") +
    theme_bw(base_size = 10) +
    theme(
      strip.text = element_text(face = "bold"),
      panel.grid.minor = element_blank()
    )
}

plot_reference_mixture_scatter <- function(results, reference_level, patient_type) {
  df <- results %>%
    filter(Reference == reference_level, PatientType == patient_type)

  lapply(method_levels, function(method_level) {
    plot_method_scatter(df, method_level)
  }) %>%
    wrap_plots(ncol = 1) +
    plot_annotation(
      tag_levels = list(method_tag_labels),
      theme = theme(
        plot.tag = element_text(size = 10, face = "plain"),
        plot.tag.position = c(0, 1)
      )
    )
}

save_publication_plot <- function(plot, filename_base, width = 16, height = 14.4) {
  ggsave(file.path(output_dir, paste0(filename_base, ".pdf")), plot, width = width, height = height)
  ggsave(file.path(output_dir, paste0(filename_base, ".png")), plot, bg = "white",
         dpi = 300, width = width, height = height)
}

figure_map <- tribble(
  ~output, ~reference, ~patient_type,
  "FS3_Split01_NormalRef_NormalMix_Scatterplot", "Normal", "Normal",
  "FS4_Split01_NormalRef_LupusMix_Scatterplot", "Normal", "Lupus",
  "FS5_Split01_LupusRef_LupusMix_Scatterplot", "Managed", "Lupus",
  "FS6_Split01_LupusRef_NormalMix_Scatterplot", "Managed", "Normal",
  "FS7_Split01_Combined20Ref_NormalMix_Scatterplot", "Combined 20", "Normal",
  "FS8_Split01_Combined20Ref_LupusMix_Scatterplot", "Combined 20", "Lupus",
  "FS9_Split01_Combined40Ref_NormalMix_Scatterplot", "Combined 40", "Normal",
  "FS10_Split01_Combined40Ref_NormalMix_Scatterplot", "Combined 40", "Normal",
  "FS11_Split01_Combined40Ref_LupusMix_Scatterplot", "Combined 40", "Lupus"
)

for (i in seq_len(nrow(figure_map))) {
  save_publication_plot(
    plot_reference_mixture_scatter(
      combined_all,
      figure_map$reference[[i]],
      figure_map$patient_type[[i]]
    ),
    figure_map$output[[i]]
  )
}
