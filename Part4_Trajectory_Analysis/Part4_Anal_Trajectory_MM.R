# ============================================================
# Part 4 | Trajectory analysis of biomarkers by MM onset time
# Script type : Anal (analysis only)
# Input       : data_processed/ukb_analysis.rds
# Output      : Part_4_Table/Trajectory_descriptive.csv
#               Part_4_Table/Trajectory_sample_sizes.csv
#               Part_4_Table/Trajectory_ANOVA_FDR.csv
#               Part_4_Table/Trajectory_ordered_regression.csv
# ============================================================


# ==================== Step 0 | Preparation ====================

## -------------------- Step 0.1 | Set Working Directory --------------------
setwd("~/Downloads/Claude Code MM/Part4_Trajectory_Analysis")

## -------------------- Step 0.2 | Path Definitions --------------------
PATH_PROCESSED <- "../data_processed"
PATH_TABLE     <- "Part_4_Table"

dir.create(PATH_TABLE, showWarnings = FALSE, recursive = TRUE)

## -------------------- Step 0.3 | Load Packages --------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})


# ==================== Step 1 | Load Data ====================

ukb_analysis <- readRDS(file.path(PATH_PROCESSED, "ukb_analysis.rds"))

cat("Analysis dataset loaded:\n")
cat("  N =",           nrow(ukb_analysis), "\n")
cat("  Incident MM =", sum(ukb_analysis$event == 1, na.rm = TRUE), "\n\n")


# ==================== Step 2 | Define Target Biomarkers ====================
# Category order: alphabetical, Others last

target_biomarkers <- list(
  "Hematology - Count" = c(
    "red_blood_cell_count",
    "haemoglobin",
    "haematocrit",
    "reticulocyte_count"
  ),
  "Hematology - Morphology" = c(
    "mean_reticulocyte_volume",
    "mean_corpuscular_volume",
    "mean_corpuscular_haemoglobin",
    "red_blood_cell_width",
    "mean_sphered_cell_volume"
  ),
  "Inflammation" = c(
    "white_blood_cell_count",
    "neutrophil_count",
    "neutrophil_percentage",
    "lymphocyte_percentage",
    "monocyte_count",
    "eosinophil_count"
  ),
  "Kidney" = c(
    "cystatin_c"
  ),
  "Protein Metabolism" = c(
    "total_protein",
    "albumin",
    "albumin_globulin_ratio"
  ),
  "Others" = c(
    "corrected_calcium"
  )
)

## -------------------- Step 2.1 | Name Lookup Maps --------------------
biomarker_display_names <- c(
  white_blood_cell_count       = "White blood cell count",
  neutrophil_count             = "Neutrophil count",
  neutrophil_percentage        = "Neutrophil percentage",
  lymphocyte_percentage        = "Lymphocyte percentage",
  monocyte_count               = "Monocyte count",
  eosinophil_count             = "Eosinophil count",
  red_blood_cell_count         = "Red blood cell count",
  haemoglobin                  = "Haemoglobin",
  haematocrit                  = "Haematocrit",
  reticulocyte_count           = "Reticulocyte count",
  mean_reticulocyte_volume     = "Mean reticulocyte volume",
  mean_corpuscular_volume      = "Mean corpuscular volume",
  mean_corpuscular_haemoglobin = "Mean corpuscular haemoglobin",
  red_blood_cell_width         = "Red blood cell width",
  mean_sphered_cell_volume     = "Mean sphered cell volume",
  total_protein                = "Total protein",
  albumin                      = "Albumin",
  albumin_globulin_ratio       = "Albumin/Globulin ratio",
  cystatin_c                   = "Cystatin C",
  corrected_calcium            = "Corrected calcium"
)

# Reverse lookup: biomarker raw name -> category label
category_map <- unlist(lapply(names(target_biomarkers), function(cat) {
  setNames(rep(cat, length(target_biomarkers[[cat]])), target_biomarkers[[cat]])
}))

all_biomarkers       <- unlist(target_biomarkers)
available_biomarkers <- intersect(all_biomarkers, names(ukb_analysis))
missing_biomarkers   <- setdiff(all_biomarkers,  names(ukb_analysis))

cat("Biomarker availability:\n")
cat("  Available:", paste(available_biomarkers, collapse = ", "), "\n")
if (length(missing_biomarkers) > 0)
  cat("  Not found:", paste(missing_biomarkers, collapse = ", "), "\n")
cat("\n")


# ==================== Step 3 | Build Trajectory Groups ====================

ukb_trajectory <- ukb_analysis %>%
  mutate(
    time_to_diagnosis = ifelse(
      !is.na(diagnosis_date),
      as.numeric(difftime(diagnosis_date, baseline_date, units = "days")) / 365.25,
      NA_real_
    ),
    trajectory_group = case_when(
      !is.na(diagnosis_date) & time_to_diagnosis > 0  & time_to_diagnosis <= 3  ~ "0-3 years",
      !is.na(diagnosis_date) & time_to_diagnosis > 3  & time_to_diagnosis <= 7  ~ "4-7 years",
      !is.na(diagnosis_date) & time_to_diagnosis > 7  & time_to_diagnosis <= 11 ~ "8-11 years",
      !is.na(diagnosis_date) & time_to_diagnosis > 11                           ~ "11+ years",
      is.na(diagnosis_date)                                                      ~ "No MM",
      TRUE                                                                       ~ "Other"
    ),
    trajectory_group = factor(trajectory_group,
                              levels = c("0-3 years", "4-7 years",
                                         "8-11 years", "11+ years", "No MM"))
  ) %>%
  filter(is.na(diagnosis_date) | (!is.na(diagnosis_date) & time_to_diagnosis > 0))

cat("Trajectory group distribution:\n")
print(table(ukb_trajectory$trajectory_group, useNA = "always"))
cat("\n")


# ==================== Step 4 | Sample Size Summary ====================

sample_size_summary <- ukb_trajectory %>%
  filter(if_all(all_of(available_biomarkers), ~ !is.na(.))) %>%
  count(trajectory_group, name = "n") %>%
  mutate(percentage = round(n / sum(n) * 100, 1)) %>%
  arrange(trajectory_group)

cat("Sample size summary (complete cases across all biomarkers):\n")
print(sample_size_summary)
cat("\n")

write.csv(
  sample_size_summary,
  file.path(PATH_TABLE, "Trajectory_sample_sizes.csv"),
  row.names = FALSE
)
cat("[OK] Saved: Trajectory_sample_sizes.csv ->", PATH_TABLE, "\n")


# ==================== Step 5 | Descriptive Statistics by Group ====================

trajectory_stats <- ukb_trajectory %>%
  select(trajectory_group, any_of(available_biomarkers)) %>%
  pivot_longer(
    cols      = any_of(available_biomarkers),
    names_to  = "biomarker",
    values_to = "value"
  ) %>%
  filter(!is.na(value), !is.na(trajectory_group)) %>%
  group_by(trajectory_group, biomarker) %>%
  summarise(
    n     = n(),
    mean  = round(mean(value,  na.rm = TRUE), 3),
    sd    = round(sd(value,    na.rm = TRUE), 3),
    .groups = "drop"
  ) %>%
  mutate(
    mean_sd       = paste0(mean, " \u00b1 ", sd),
    category      = category_map[biomarker],
    biomarker_name = ifelse(
      biomarker %in% names(biomarker_display_names),
      biomarker_display_names[biomarker],
      gsub("_", " ", biomarker)
    )
  )


# ==================== Step 6 | ANOVA (MM groups only) + FDR ====================

anova_list <- list()

for (marker in available_biomarkers) {
  md <- ukb_trajectory %>%
    filter(!is.na(.data[[marker]]),
           !is.na(trajectory_group),
           trajectory_group != "No MM") %>%
    select(trajectory_group, value = all_of(marker))

  if (nrow(md) > 0 && length(unique(md$trajectory_group)) > 1) {
    tryCatch({
      aov_s <- summary(aov(value ~ trajectory_group, data = md))
      anova_list[[marker]] <- data.frame(
        biomarker   = marker,
        f_statistic = round(aov_s[[1]]$`F value`[1], 3),
        p_value     = aov_s[[1]]$`Pr(>F)`[1],
        stringsAsFactors = FALSE
      )
    }, error = function(e) {
      anova_list[[marker]] <- data.frame(
        biomarker = marker, f_statistic = NA, p_value = NA,
        stringsAsFactors = FALSE
      )
    })
  }
}

anova_results_df <- do.call(rbind, anova_list)
rownames(anova_results_df) <- NULL

if (nrow(anova_results_df) > 0) {
  anova_results_df <- anova_results_df %>%
    filter(!is.na(p_value)) %>%
    mutate(
      p_fdr = p.adjust(p_value, method = "fdr"),
      p_fmt     = ifelse(p_value < 0.001,
                         formatC(p_value, format = "e", digits = 2),
                         sprintf("%.3f", p_value)),
      p_fdr_fmt = ifelse(p_fdr < 0.001,
                         formatC(p_fdr, format = "e", digits = 2),
                         sprintf("%.3f", p_fdr)),
      sig_raw = case_when(p_value < 0.001 ~ "***", p_value < 0.01 ~ "**",
                          p_value < 0.05 ~ "*",  p_value < 0.1 ~ ".", TRUE ~ ""),
      sig_fdr = case_when(p_fdr < 0.001 ~ "***", p_fdr < 0.01 ~ "**",
                          p_fdr < 0.05 ~ "*",    p_fdr < 0.1 ~ ".",   TRUE ~ "")
    )

  write.csv(
    anova_results_df,
    file.path(PATH_TABLE, "Trajectory_ANOVA_FDR.csv"),
    row.names = FALSE
  )
  cat("[OK] Saved: Trajectory_ANOVA_FDR.csv ->", PATH_TABLE, "\n")
}


# ==================== Step 7 | Build Wide Descriptive Table ====================

trajectory_wide <- trajectory_stats %>%
  select(category, biomarker_name, biomarker, trajectory_group, mean_sd) %>%
  pivot_wider(names_from = trajectory_group, values_from = mean_sd) %>%
  select(category, biomarker_name, biomarker,
         any_of(c("0-3 years", "4-7 years", "8-11 years", "11+ years", "No MM")))

if (nrow(anova_results_df) > 0) {
  final_table <- trajectory_wide %>%
    left_join(
      anova_results_df %>% select(biomarker, f_statistic, p_fmt, p_fdr_fmt, sig_fdr),
      by = "biomarker"
    ) %>%
    select(-biomarker) %>%
    rename(
      Category    = category,
      Biomarker   = biomarker_name,
      `F stat`    = f_statistic,
      `P value`   = p_fmt,
      `FDR P`     = p_fdr_fmt,
      Significance = sig_fdr
    )
} else {
  final_table <- trajectory_wide %>%
    select(-biomarker) %>%
    rename(Category = category, Biomarker = biomarker_name) %>%
    mutate(`F stat` = NA, `P value` = NA, `FDR P` = NA, Significance = "")
}

final_table <- final_table %>%
  arrange(Category, Biomarker)

write.csv(
  final_table,
  file.path(PATH_TABLE, "Trajectory_descriptive.csv"),
  row.names = FALSE
)
cat("[OK] Saved: Trajectory_descriptive.csv ->", PATH_TABLE, "\n\n")

cat("Descriptive table (Mean +/- SD by trajectory group):\n")
print(final_table)
cat("\n")

if (nrow(anova_results_df) > 0) {
  n_sig <- sum(anova_results_df$sig_fdr != "", na.rm = TRUE)
  cat("ANOVA: ", n_sig, "/", nrow(anova_results_df),
      "biomarkers significant after FDR correction (p < 0.05)\n\n")
}


# ==================== Step 8 | Ordered-Group Linear Regression ====================
# Group coding: No MM = 0, 11+ years = 1, 8-11 years = 2, 4-7 years = 3, 0-3 years = 4
# Positive beta -> higher biomarker value closer to MM diagnosis

ukb_trajectory <- ukb_trajectory %>%
  mutate(
    group_numeric = as.numeric(factor(
      trajectory_group,
      levels = c("No MM", "11+ years", "8-11 years", "4-7 years", "0-3 years"),
      ordered = TRUE
    )) - 1L
  )

reg_list <- list()

for (marker in available_biomarkers) {
  model_data <- ukb_trajectory %>%
    select(all_of(marker), group_numeric, age, sex) %>%
    drop_na()

  if (n_distinct(model_data$group_numeric) > 1 && nrow(model_data) > 10) {
    tryCatch({
      fit   <- lm(
        reformulate(c("group_numeric", "age", "sex"), response = marker),
        data = model_data
      )
      smry  <- summary(fit)
      coefs <- coef(smry)

      if ("group_numeric" %in% rownames(coefs)) {
        ci <- confint(fit)["group_numeric", ]
        cr <- coefs["group_numeric", ]
        reg_list[[marker]] <- data.frame(
          biomarker = marker,
          beta      = cr["Estimate"],
          se        = cr["Std. Error"],
          ci_lower  = ci[1],
          ci_upper  = ci[2],
          p_value   = cr["Pr(>|t|)"],
          n         = nrow(model_data),
          stringsAsFactors = FALSE
        )
      }
    }, error = function(e) {
      cat("  Warning:", marker, "-", e$message, "\n")
    })
  }
}

if (length(reg_list) > 0) {
  reg_results <- do.call(rbind, reg_list)
  rownames(reg_results) <- NULL

  reg_results$p_fdr <- p.adjust(reg_results$p_value, method = "fdr")

  final_reg_table <- reg_results %>%
    mutate(
      across(c(beta, se, ci_lower, ci_upper), ~ round(., 4)),
      beta_ci   = sprintf("%.4f (%.4f to %.4f)", beta, ci_lower, ci_upper),
      p_fmt     = ifelse(p_value < 0.001,
                         formatC(p_value, format = "e", digits = 2),
                         sprintf("%.4f", p_value)),
      p_fdr_fmt = ifelse(p_fdr < 0.001,
                         formatC(p_fdr, format = "e", digits = 2),
                         sprintf("%.4f", p_fdr)),
      sig = case_when(
        p_fdr < 0.001 ~ "***", p_fdr < 0.01 ~ "**",
        p_fdr < 0.05  ~ "*",   p_fdr < 0.1  ~ ".",
        TRUE          ~ ""
      ),
      category      = category_map[biomarker],
      biomarker_name = ifelse(
        biomarker %in% names(biomarker_display_names),
        biomarker_display_names[biomarker],
        gsub("_", " ", biomarker)
      )
    ) %>%
    select(category, biomarker_name, biomarker, n,
           beta, se, ci_lower, ci_upper, beta_ci,
           `P value` = p_fmt, `FDR P` = p_fdr_fmt,
           Significance = sig) %>%
    arrange(category, biomarker_name)

  write.csv(
    final_reg_table,
    file.path(PATH_TABLE, "Trajectory_ordered_regression.csv"),
    row.names = FALSE
  )
  cat("[OK] Saved: Trajectory_ordered_regression.csv ->", PATH_TABLE, "\n\n")

  cat("Ordered-group regression results\n")
  cat("  Model: biomarker ~ group_numeric + age + sex\n")
  cat("  Coding: No MM=0, 11+ years=1, 8-11 years=2, 4-7 years=3, 0-3 years=4\n")
  cat("  Positive beta: higher value closer to MM diagnosis\n\n")
  print(final_reg_table)

  n_sig_reg <- sum(final_reg_table$Significance != "", na.rm = TRUE)
  cat("\nRegression: ", n_sig_reg, "/", nrow(final_reg_table),
      "biomarkers with significant linear trend (FDR < 0.05)\n")

  if (n_sig_reg > 0) {
    cat("Strongest trends:\n")
    print(
      final_reg_table %>%
        filter(Significance != "") %>%
        arrange(desc(abs(beta))) %>%
        select(category, biomarker_name, beta_ci, `FDR P`, Significance) %>%
        head(5)
    )
  }
} else {
  cat("No regression results generated. Check data.\n")
}


# ==================== Step 9 | Final Summary ====================

cat("\n===== Part4 Trajectory Analysis complete =====\n")
cat("Files saved to:", PATH_TABLE, "\n")
cat("  Trajectory_sample_sizes.csv\n")
cat("  Trajectory_descriptive.csv\n")
if (nrow(anova_results_df) > 0)
  cat("  Trajectory_ANOVA_FDR.csv\n")
cat("  Trajectory_ordered_regression.csv\n")
