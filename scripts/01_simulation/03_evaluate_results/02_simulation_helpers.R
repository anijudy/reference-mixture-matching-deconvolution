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

read_truth_split <- function(split_id) {

  # Base path to split truth
  truth_base <- file.path(
    project_root, "data", "lupus_splits",
    split_id, "truth/subject_info"
  )

  # Managed truth
  truth_managed <- read.csv(
    file.path(truth_base, "managed_mix_info.csv"),
    header = TRUE
  )

  # Normal truth
  truth_normal <- read.csv(
    file.path(truth_base, "normal_mix_info.csv"),
    header = TRUE
  )

  # Convert to fractions (same logic as before)
  truth_managed_frac <- truth_managed %>%
    column_to_rownames("donor_id") %>%
    select(B:T8) %>%
    as.matrix() %>%
    apply(1, function(x) x / sum(x)) %>%
    t()

  truth_normal_frac <- truth_normal %>%
    column_to_rownames("donor_id") %>%
    select(B:T8) %>%
    as.matrix() %>%
    apply(1, function(x) x / sum(x)) %>%
    t()

  # Combine
  truth_frac <- rbind(truth_managed_frac,
                      truth_normal_frac)

  # Identify normal patients
  normal_patients <- rownames(truth_normal_frac)

  list(
    truth_frac = truth_frac,
    normal_patients = normal_patients
  )
}


# Read in Results for All Methods ----------

## Helper readers ----------

### CSx ----------
read_csx <- function(path) {
  read.table(path, header = TRUE) %>%
    column_to_rownames("Mixture") %>%
    select(1:9)
}

### MuSiC2 ----------
read_music2 <- function(path) {
  res <- readRDS(path)$Est.prop
  rownames(res) <- gsub("\\.", "-", rownames(res))
  rownames(res) <- gsub("X", "", rownames(res))
  res
}

### Scaden ----------
read_scaden <- function(path) {
  read.table(path, header = TRUE)
}

### BLADE ----------
read_blade <- function(path) {
  read.csv(path, header = TRUE, row.names = 1)
}

### InstaPrism ----------
read_instaprism <- function(path) {
  res <- readRDS(path)
  theta <- t(res@Post.ini.ct@theta)
  theta
}

## Process for All Methods ----------

read_results_split <- function(split_id) {

  base_path <- file.path(
    project_root, "results_splits",
    split_id
  )

  # CSx S

  csx_s_folders <- c("Managed_S", "Normal_S",
                     "Combined20_S", "Combined40_S")

  csx_s <- lapply(csx_s_folders, function(folder) {

    file_path <- file.path(
      base_path, "CSx", folder,
      "CIBERSORTx_Adjusted.txt"
    )

    if (!file.exists(file_path)) {
      message("Skipping missing file: ", file_path)
      return(NULL)
    }

    temp <- read_csx(file_path)

    temp %>%
      rownames_to_column("PatientID") %>%
      mutate(
        Reference = gsub("_S", "", folder),
        Method = "CSx S"
      )
  })

  csx_s <- bind_rows(csx_s)

  # CSx NS

  csx_ns_folders <- c("Managed_NS", "Normal_NS",
                      "Combined20_NS", "Combined40_NS")

  csx_ns <- lapply(csx_ns_folders, function(folder) {

    temp <- read_csx(
      file.path(base_path, "CSx", folder,
                "CIBERSORTx_Results.txt")
    )

    temp %>%
      rownames_to_column("PatientID") %>%
      mutate(Reference = gsub("_NS", "", folder),
             Method = "CSx NS")
  })

  csx_ns <- bind_rows(csx_ns)

  # MuSiC2

  music2_files <- c("managed_est.rds",
                    "normal_est.rds",
                    "combined20_est.rds",
                    "combined40_est.rds")

  music2 <- lapply(music2_files, function(file) {

    temp <- read_music2(
      file.path(base_path, "MuSiC2", file)
    )

    temp %>%
      as.data.frame() %>%
      rownames_to_column("PatientID") %>%
      mutate(Reference = gsub("_est.rds", "", file),
             Method = "MuSiC2")
  })

  music2 <- bind_rows(music2)

  # Scaden

  conds <- c("managed","normal","combined20","combined40")

  scaden <- lapply(conds, function(folder) {

    temp <- read_scaden(
      file.path(base_path, "Scaden_MultiSubject", folder,
                "scaden_predictions.txt")
    )

    temp %>%
      rownames_to_column("PatientID") %>%
      mutate(Reference = folder,
             Method = "Scaden")
  })

  scaden <- bind_rows(scaden)

  # DISSECT

  dissect <- lapply(conds, function(folder) {

    temp <- read_scaden(
      file.path(base_path, "DISSECT", folder,
                "dissect_fractions.txt")
    )

    temp %>%
      rownames_to_column("PatientID") %>%
      mutate(Reference = folder,
             Method = "DISSECT")
  })

  dissect <- bind_rows(dissect)

  # InstaPrism

  instaprism <- lapply(conds, function(folder) {

    temp <- read_instaprism(
      file.path(base_path, "InstaPrism", folder,
                paste0(folder, "_deconv_res.rds"))
    )

    temp %>%
      as.data.frame() %>%
      rownames_to_column("PatientID") %>%
      mutate(Reference = folder,
             Method = "InstaPrism")
  })

  instaprism <- bind_rows(instaprism)

  # BLADE

  blade <- lapply(conds, function(folder) {

    temp <- read_blade(
      file.path(base_path, "BLADE", folder,
                "fractions.csv")
    )

    temp %>%
      rownames_to_column("PatientID") %>%
      mutate(Reference = folder,
             Method = "BLADE")
  })

  blade <- bind_rows(blade)

  # Combine All

  combined_all <- bind_rows(
    csx_s,
    csx_ns,
    music2,
    scaden,
    dissect,
    instaprism,
    blade
  ) %>%
    pivot_longer(
      cols = -c(PatientID, Reference, Method),
      names_to = "CellType",
      values_to = "Proportion"
    )

  return(combined_all)
}

# Process Data Frame ----------

process_long_results <- function(combined_all,
                                 truth_frac,
                                 normal_patients,
                                 celltypes) {

  # 1. Add Truth, Bias, PercentBias
  combined_all <- combined_all %>%
    rowwise() %>%
    mutate(
      Truth = truth_frac[PatientID, CellType],
      Bias = Proportion - Truth,
      PercentBias = ifelse(Truth == 0, NA,
                           (Bias / Truth) * 100)
    ) %>%
    ungroup()

  # 2. Add PatientType
  combined_all <- combined_all %>%
    mutate(
      PatientType = ifelse(PatientID %in% normal_patients,
                           "Normal", "Lupus"),
      PatientType = factor(PatientType,
                           levels = c("Normal", "Lupus"))
    )

  # 3. Recode Reference
  combined_all <- combined_all %>%
    mutate(
      Reference = tolower(Reference),
      Reference = dplyr::recode(
        Reference,
        "managed"    = "Managed",
        "normal"     = "Normal",
        "combined20" = "Combined 20",
        "combined40" = "Combined 40"
      ),
      Reference = factor(
        Reference,
        levels = c("Managed", "Normal",
                   "Combined 20", "Combined 40")
      )
    )

  # 4. Add Match Column
  combined_all <- combined_all %>%
    mutate(
      Match = case_when(
        (Reference == "Managed" & PatientType == "Lupus")  ~ "Match",
        (Reference == "Normal"  & PatientType == "Normal") ~ "Match",
        (Reference == "Managed" & PatientType == "Normal") ~ "Mismatch",
        (Reference == "Normal"  & PatientType == "Lupus")  ~ "Mismatch",
        TRUE ~ as.character(Reference)
      ),
      Match = factor(
        Match,
        levels = c("Match", "Mismatch",
                   "Combined 20", "Combined 40")
      )
    )

  # 5. Ensure Method & CellType Factors
  combined_all$CellType <- factor(
    combined_all$CellType,
    levels = celltypes
  )

  combined_all$Method <- factor(
    combined_all$Method,
    levels = c("CSx S", "CSx NS",
               "MuSiC2", "BLADE",
               "InstaPrism", "DISSECT",
               "Scaden")
  )

  # 6. RMSE Per Patient
  rmse_by_patient_all <- combined_all %>%
    group_by(PatientID, Reference, Method) %>%
    summarise(
      RMSE = sqrt(mean((Proportion - Truth)^2,
                       na.rm = TRUE)),
      .groups = "drop"
    ) %>%
    mutate(
      PatientType = ifelse(PatientID %in% normal_patients,
                           "Normal", "Lupus"),
      PatientType = factor(PatientType,
                           levels = c("Normal", "Lupus")),
      Match = case_when(
        (Reference == "Managed" & PatientType == "Lupus")  ~ "Match",
        (Reference == "Normal"  & PatientType == "Normal") ~ "Match",
        (Reference == "Managed" & PatientType == "Normal") ~ "Mismatch",
        (Reference == "Normal"  & PatientType == "Lupus")  ~ "Mismatch",
        TRUE ~ as.character(Reference)
      ),
      Match = factor(
        Match,
        levels = c("Match", "Mismatch",
                   "Combined 20", "Combined 40")
      )
    )

  # 7. Median RMSE
  median_rmse <- rmse_by_patient_all %>%
    group_by(Method, Match, PatientType) %>%
    summarise(
      Median_RMSE = median(RMSE, na.rm = TRUE),
      .groups = "drop"
    )

  # 8. Pearson Correlation Per Patient
  pearson_cor <- combined_all %>%
    group_by(Method, Match, CellType, PatientType) %>%
    summarise(
      n = sum(complete.cases(Truth, Proportion)),
      Pearson = cor(Truth, Proportion,
                    method = "pearson",
                    use = "complete.obs"),
      .groups = "drop"
    )
  # 9. Lin's CCC
  lin_ccc <- combined_all %>%
    group_by(Method, Match, CellType, PatientType) %>%
    summarise(
      n = sum(complete.cases(Truth, Proportion)),
      ccc = tryCatch(
        CCC(Truth, Proportion)$rho.c$est,
        error = function(e) NA_real_
      ),
      .groups = "drop"
    )

  # Return Everything
  return(list(
    combined_all = combined_all,
    rmse_by_patient_all = rmse_by_patient_all,
    median_rmse = median_rmse,
    lin_ccc = lin_ccc,
    pearson_cor = pearson_cor
  ))
}

# Function for Plots ----------
## Figure 3 RMSE Two Panel Plots ----------
plot_rmse_two_panels <- function(rmse_by_patient_all) {

  rmse_normal <- rmse_by_patient_all %>%
    filter(PatientType == "Normal")

  rmse_lupus <- rmse_by_patient_all %>%
    filter(PatientType == "Lupus")

  make_plot <- function(data, title) {
    ggplot(data, aes(x = Match, y = RMSE)) +
      geom_boxplot(
        outlier.shape = NA,
        fill = NA,
        color = "black"
      ) +
      geom_jitter(
        color = ifelse(unique(data$PatientType) == "Normal",
                       "#1f78b4", "#e31a1c"),
        width = 0.2,
        size = 0.5
      ) +
      facet_wrap(~ Method, scales = "free_y", ncol = 4) +
      labs(
        title = title,
        x = NULL,
        y = "RMSE"
      ) +
      theme_minimal() +
      theme(
        legend.position = "none",
        axis.text.x = element_text(angle = 30, hjust = 1)
      )
  }

  p1 <- make_plot(rmse_normal,
                  "RMSE by Method - Normal Patients")

  p2 <- make_plot(rmse_lupus,
                  "RMSE by Method - Lupus Patients")

  return(p1 / p2)
}

## Figure 4 Lin's CCC/Pearson Correlation Heatmap ----------
plot_correlation_heatmap <- function(data,
                                     metric_col,
                                     min_val = -0.6,
                                     max_val = 1.0,
                                     metric_name = "Correlation") {

  ggplot(data,
         aes(x = CellType,
             y = Match,
             fill = .data[[metric_col]])) +

    geom_tile() +

    geom_text(aes(label = sprintf("%.2f",
                                  .data[[metric_col]])),
              size = 3) +

    facet_grid(Method ~ PatientType) +

    scale_fill_gradient2(
      limits = c(min_val, max_val),
      midpoint = (min_val + max_val) / 2,
      name = metric_name,
      low = "blue",
      mid = "white",
      high = "red"
    ) +

    labs(
      x = NULL,
      y = NULL,
      title = paste0(metric_name,
                     " by Method, Match and Cell Type")
    ) +

    theme_minimal(base_size = 11) +
    theme(
      strip.text = element_text(face = "bold"),
      panel.grid = element_blank()
    )
}
# Figure 2 Median RMSE Line Plot ----------
plot_median_rmse <- function(median_rmse) {

  ggplot(median_rmse,
         aes(x = Match,
             y = Median_RMSE,
             group = Method,
             color = Method)) +
    geom_line() +
    geom_point() +
    facet_wrap(~ PatientType) +
    labs(
      title = "Median RMSE by Method and Match",
      x = NULL,
      y = "Median RMSE"
    ) +
    theme_minimal() +
    theme(legend.position = "right") +
    scale_color_manual(
      values = RColorBrewer::brewer.pal(7, "Set1")
    )
}
