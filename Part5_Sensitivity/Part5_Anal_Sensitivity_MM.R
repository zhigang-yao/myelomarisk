# ============================================================
# Part 5 | Sensitivity Analyses — Cox & Fine-Gray
# Script type : Anal (analysis only)
# Input       : data_processed/ukb_analysis.rds
#               data_processed/ukb_analysis_2year_exclusion.rds
#               data_processed/ukb_analysis_biomarker_cc.rds
#               data_processed/ukb_analysis_fine_gray.rds
# Output      : Part_5_Table/Sensitivity_Cox_Results.csv
# Run BEFORE  : Part5_Anal_EValue_MM.R
# ============================================================


# ==================== Step 0 | Preparation ====================

## -------------------- Step 0.1 | Set Working Directory --------------------
setwd("C:/Users/l1243/Desktop/Collaborative Projects A/Claude Code MM/Part5_Sensitivity")

## -------------------- Step 0.2 | Path Definitions --------------------
PATH_PROCESSED <- "../data_processed"
PATH_TABLE     <- "Part_5_Table"

dir.create(PATH_TABLE, showWarnings = FALSE, recursive = TRUE)

## -------------------- Step 0.3 | Load Packages --------------------
suppressPackageStartupMessages({
  library(survival)
  library(dplyr)
  library(cmprsk)
})


# ==================== Step 1 | Load Data ====================

ukb_analysis           <- readRDS(file.path(PATH_PROCESSED, "ukb_analysis.rds"))
ukb_analysis_2year     <- readRDS(file.path(PATH_PROCESSED, "ukb_analysis_2year_exclusion.rds"))
ukb_analysis_complete  <- readRDS(file.path(PATH_PROCESSED, "ukb_analysis_biomarker_cc.rds"))
ukb_analysis_fine_gray <- readRDS(file.path(PATH_PROCESSED, "ukb_analysis_fine_gray.rds"))

cat("Datasets loaded:\n")
cat("  Main (imputed):          n =", nrow(ukb_analysis), "\n")
cat("  2-year exclusion:        n =", nrow(ukb_analysis_2year), "\n")
cat("  Complete-case:           n =", nrow(ukb_analysis_complete), "\n")
cat("  Fine-Gray:               n =", nrow(ukb_analysis_fine_gray), "\n\n")


# ==================== Step 2 | Define Covariates ====================

required_base_vars      <- c("age", "sex", "ethnic", "education_college", "income", "tdi")
required_lifestyle_vars <- c("smoking", "drinking_frequency", "ipaq_activity_group", "sleep_duration_cat")
required_health_vars    <- c("BMI", "baseline_cvd", "baseline_t2d",
                             "baseline_hypertension", "family_has_cancer", "prs_tertile")
missing_indicator_vars  <- c("ipaq_activity_group_missing", "income_missing", "family_has_cancer_missing")

## ---- 2.1 Main analysis covariates (imputed data, with missing indicators) ----
covariates_model1_main <- c(
  intersect(required_base_vars, names(ukb_analysis)),
  intersect("income_missing",                                  names(ukb_analysis))
)
covariates_model2_main <- c(
  intersect(required_base_vars,      names(ukb_analysis)),
  intersect(required_lifestyle_vars, names(ukb_analysis)),
  intersect(c("income_missing", "ipaq_activity_group_missing"), names(ukb_analysis))
)
covariates_model3_main <- c(
  intersect(required_base_vars,      names(ukb_analysis)),
  intersect(required_lifestyle_vars, names(ukb_analysis)),
  intersect(required_health_vars,    names(ukb_analysis)),
  intersect(missing_indicator_vars,  names(ukb_analysis))
)

cat("Main analysis covariates:\n")
cat("  Model 1:", paste(covariates_model1_main, collapse = ", "), "\n")
cat("  Model 2:", paste(covariates_model2_main, collapse = ", "), "\n")
cat("  Model 3:", paste(covariates_model3_main, collapse = ", "), "\n\n")

## ---- 2.2 Complete-case covariates (no missing indicators) ----
covariates_model1_cc <- intersect(required_base_vars, names(ukb_analysis_complete))
covariates_model2_cc <- c(
  intersect(required_base_vars,      names(ukb_analysis_complete)),
  intersect(required_lifestyle_vars, names(ukb_analysis_complete))
)
covariates_model3_cc <- c(
  intersect(required_base_vars,      names(ukb_analysis_complete)),
  intersect(required_lifestyle_vars, names(ukb_analysis_complete)),
  intersect(required_health_vars,    names(ukb_analysis_complete))
)

cat("Complete-case covariates (no missing indicators):\n")
cat("  Model 1:", paste(covariates_model1_cc, collapse = ", "), "\n")
cat("  Model 2:", paste(covariates_model2_cc, collapse = ", "), "\n")
cat("  Model 3:", paste(covariates_model3_cc, collapse = ", "), "\n\n")


# ==================== Step 3 | Define Target Biomarkers ====================
# Category order: alphabetical A-Z, Others last
# Within-category: alphabetical by display name

target_biomarkers <- list(
  "Hematology_Count" = c(
    "haematocrit",
    "haemoglobin",
    "red_blood_cell_count",
    "reticulocyte_count"
  ),
  "Hematology_Morphology" = c(
    "mean_corpuscular_haemoglobin",
    "mean_corpuscular_volume",
    "mean_reticulocyte_volume",
    "mean_sphered_cell_volume",
    "red_blood_cell_width"
  ),
  "Inflammation" = c(
    "eosinophil_count",
    "lymphocyte_percentage",
    "monocyte_count",
    "neutrophil_count",
    "neutrophil_percentage",
    "white_blood_cell_count"
  ),
  "Kidney" = c(
    "cystatin_c"
  ),
  "Protein_Metabolism" = c(
    "albumin",
    "albumin_globulin_ratio",
    "total_protein"
  ),
  "Others" = c(
    "corrected_calcium"
  )
)

category_display_names <- c(
  Hematology_Count      = "Hematology - Count",
  Hematology_Morphology = "Hematology - Morphology",
  Inflammation          = "Inflammation",
  Kidney                = "Kidney",
  Protein_Metabolism    = "Protein Metabolism",
  Others                = "Others"
)

all_biomarkers <- unlist(target_biomarkers)
cat("Biomarkers available in main dataset:",
    length(intersect(all_biomarkers, names(ukb_analysis))), "/",
    length(all_biomarkers), "\n\n")


# ==================== Step 4 | Cox Analysis Function ====================

perform_cox_analysis <- function(biomarker, model_covariates, model_name,
                                 data, analysis_label) {
  required_vars <- c("followup_time", "event", biomarker, model_covariates)
  missing_vars  <- setdiff(required_vars, names(data))

  if (length(missing_vars) > 0) {
    return(data.frame(
      Analysis  = analysis_label, Biomarker = biomarker, Model = model_name,
      N = NA, HR = NA, CI_lower = NA, CI_upper = NA, P_value = NA,
      Note = paste("Missing vars:", paste(missing_vars, collapse = ", "))
    ))
  }

  analysis_data <- data %>%
    dplyr::select(all_of(required_vars)) %>%
    dplyr::filter(!is.na(followup_time), !is.na(event),
                  !is.na(.data[[biomarker]]), followup_time > 0)

  if (nrow(analysis_data) < 1000)
    return(data.frame(
      Analysis = analysis_label, Biomarker = biomarker, Model = model_name,
      N = nrow(analysis_data), HR = NA, CI_lower = NA, CI_upper = NA,
      P_value = NA, Note = "Sample too small"
    ))

  if (sum(analysis_data$event == 1) < 10)
    return(data.frame(
      Analysis = analysis_label, Biomarker = biomarker, Model = model_name,
      N = nrow(analysis_data), HR = NA, CI_lower = NA, CI_upper = NA,
      P_value = NA, Note = "Events too few"
    ))

  tryCatch({
    bm_sd <- sd(analysis_data[[biomarker]], na.rm = TRUE)
    if (is.na(bm_sd) || bm_sd == 0)
      return(data.frame(
        Analysis = analysis_label, Biomarker = biomarker, Model = model_name,
        N = nrow(analysis_data), HR = NA, CI_lower = NA, CI_upper = NA,
        P_value = NA, Note = "No variation"
      ))

    zname <- paste0(biomarker, "_zscore")
    analysis_data[[zname]] <- scale(analysis_data[[biomarker]])[, 1]

    formula_str <- paste0(
      "Surv(followup_time, event) ~ ", zname,
      if (length(model_covariates) > 0)
        paste0(" + ", paste(model_covariates, collapse = " + "))
      else ""
    )
    fit <- coxph(as.formula(formula_str), data = analysis_data)
    s   <- summary(fit)

    if (!zname %in% rownames(s$coefficients))
      return(data.frame(
        Analysis = analysis_label, Biomarker = biomarker, Model = model_name,
        N = nrow(analysis_data), HR = NA, CI_lower = NA, CI_upper = NA,
        P_value = NA, Note = "Coefficient not found"
      ))

    row_idx  <- which(rownames(s$coefficients) == zname)
    hr       <- s$coefficients[row_idx, "exp(coef)"]
    se       <- s$coefficients[row_idx, "se(coef)"]
    p_value  <- s$coefficients[row_idx, "Pr(>|z|)"]
    ci_lower <- exp(log(hr) - 1.96 * se)
    ci_upper <- exp(log(hr) + 1.96 * se)

    data.frame(
      Analysis  = analysis_label,
      Biomarker = biomarker,
      Model     = model_name,
      N         = nrow(analysis_data),
      HR        = round(hr,       3),
      CI_lower  = round(ci_lower, 3),
      CI_upper  = round(ci_upper, 3),
      P_value   = p_value,
      Note      = "Success"
    )
  }, error = function(e) {
    data.frame(
      Analysis = analysis_label, Biomarker = biomarker, Model = model_name,
      N = nrow(analysis_data), HR = NA, CI_lower = NA, CI_upper = NA,
      P_value = NA, Note = paste("Error:", substr(e$message, 1, 60))
    )
  })
}


# ==================== Step 5 | Fine-Gray Analysis Function ====================

perform_fg_analysis <- function(biomarker, covariates, data,
                                analysis_label = "Sensitivity_FineGray") {
  required_vars <- c("fg_time", "fg_event", biomarker, covariates)
  missing_vars  <- setdiff(required_vars, names(data))

  if (length(missing_vars) > 0)
    return(data.frame(
      Analysis = analysis_label, Biomarker = biomarker, Model = "Fine-Gray",
      N = NA, HR = NA, CI_lower = NA, CI_upper = NA, P_value = NA,
      Note = paste("Missing vars:", paste(missing_vars, collapse = ", "))
    ))

  analysis_data <- data %>%
    dplyr::select(all_of(required_vars)) %>%
    dplyr::filter(!is.na(fg_time), fg_time > 0,
                  !is.na(fg_event), fg_event %in% c(0, 1, 2),
                  !is.na(.data[[biomarker]]))

  if (nrow(analysis_data) < 1000)
    return(data.frame(
      Analysis = analysis_label, Biomarker = biomarker, Model = "Fine-Gray",
      N = nrow(analysis_data), HR = NA, CI_lower = NA, CI_upper = NA,
      P_value = NA, Note = "Sample too small"
    ))

  if (sum(analysis_data$fg_event == 1) < 10)
    return(data.frame(
      Analysis = analysis_label, Biomarker = biomarker, Model = "Fine-Gray",
      N = nrow(analysis_data), HR = NA, CI_lower = NA, CI_upper = NA,
      P_value = NA, Note = "Events too few"
    ))

  tryCatch({
    bm_sd <- sd(analysis_data[[biomarker]], na.rm = TRUE)
    if (is.na(bm_sd) || bm_sd == 0)
      return(data.frame(
        Analysis = analysis_label, Biomarker = biomarker, Model = "Fine-Gray",
        N = nrow(analysis_data), HR = NA, CI_lower = NA, CI_upper = NA,
        P_value = NA, Note = "No variation"
      ))

    bm_z  <- as.numeric(scale(analysis_data[[biomarker]])[, 1])
    cov_df <- analysis_data[, covariates, drop = FALSE]
    X      <- model.matrix(~ ., data = cov_df)[, -1, drop = FALSE]
    cov1   <- cbind(bm_z = bm_z, X)

    fit <- cmprsk::crr(
      ftime    = analysis_data$fg_time,
      fstatus  = analysis_data$fg_event,
      cov1     = cov1,
      failcode = 1,
      cencode  = 0
    )
    s <- summary(fit)

    if (!"bm_z" %in% rownames(s$coef))
      return(data.frame(
        Analysis = analysis_label, Biomarker = biomarker, Model = "Fine-Gray",
        N = nrow(analysis_data), HR = NA, CI_lower = NA, CI_upper = NA,
        P_value = NA, Note = "Coefficient not found"
      ))

    row_idx  <- which(rownames(s$coef) == "bm_z")
    hr       <- s$coef[row_idx, "exp(coef)"]
    se       <- s$coef[row_idx, "se(coef)"]
    p_value  <- s$coef[row_idx, "p-value"]
    ci_lower <- exp(log(hr) - 1.96 * se)
    ci_upper <- exp(log(hr) + 1.96 * se)

    data.frame(
      Analysis  = analysis_label,
      Biomarker = biomarker,
      Model     = "Fine-Gray",
      N         = nrow(analysis_data),
      HR        = round(hr,       3),
      CI_lower  = round(ci_lower, 3),
      CI_upper  = round(ci_upper, 3),
      P_value   = p_value,
      Note      = "Success"
    )
  }, error = function(e) {
    data.frame(
      Analysis = analysis_label, Biomarker = biomarker, Model = "Fine-Gray",
      N = nrow(analysis_data), HR = NA, CI_lower = NA, CI_upper = NA,
      P_value = NA, Note = paste("Error:", substr(e$message, 1, 60))
    )
  })
}


# ==================== Step 6 | Run Analyses ====================

results_list <- list()

## ---- 6.1 Main analysis: imputed data (Models 1-3) ----
cat("================ Main analysis: imputed data (ukb_analysis) ================\n")
for (cat_key in names(target_biomarkers)) {
  cat("\n=== Category:", cat_key, "===\n")
  bms <- intersect(target_biomarkers[[cat_key]], names(ukb_analysis))
  for (bm in bms) {
    for (i in 1:3) {
      covs  <- list(covariates_model1_main, covariates_model2_main, covariates_model3_main)[[i]]
      mname <- paste("Model", i)
      res   <- perform_cox_analysis(bm, covs, mname, ukb_analysis, "Main")
      results_list[[paste("Main", bm, mname, sep = "_")]] <- res
      if (res$Note == "Success")
        cat("  ", bm, "-", mname, "OK (N=", res$N, ", HR=", res$HR,
            ", p=", formatC(res$P_value, format = "e", digits = 2), ")\n", sep = "")
      else
        cat("  ", bm, "-", mname, ": ", res$Note, "\n", sep = "")
    }
  }
}

## ---- 6.2 Sensitivity A: 2-year exclusion ----
cat("\n================ Sensitivity A: 2-year exclusion (ukb_analysis_2year) ================\n")
for (cat_key in names(target_biomarkers)) {
  cat("\n=== Category:", cat_key, "===\n")
  bms <- intersect(target_biomarkers[[cat_key]], names(ukb_analysis_2year))
  for (bm in bms) {
    for (i in 1:3) {
      covs  <- list(covariates_model1_main, covariates_model2_main, covariates_model3_main)[[i]]
      mname <- paste("Model", i)
      res   <- perform_cox_analysis(bm, covs, mname, ukb_analysis_2year, "Sensitivity_2year")
      results_list[[paste("2year", bm, mname, sep = "_")]] <- res
      if (res$Note == "Success")
        cat("  ", bm, "-", mname, "OK (N=", res$N, ", HR=", res$HR,
            ", p=", formatC(res$P_value, format = "e", digits = 2), ")\n", sep = "")
      else
        cat("  ", bm, "-", mname, ": ", res$Note, "\n", sep = "")
    }
  }
}

## ---- 6.3 Sensitivity B: complete-case ----
cat("\n================ Sensitivity B: complete-case (ukb_analysis_biomarker_cc) ================\n")
for (cat_key in names(target_biomarkers)) {
  cat("\n=== Category:", cat_key, "===\n")
  bms <- intersect(target_biomarkers[[cat_key]], names(ukb_analysis_complete))
  for (bm in bms) {
    for (i in 1:3) {
      covs  <- list(covariates_model1_cc, covariates_model2_cc, covariates_model3_cc)[[i]]
      mname <- paste("Model", i)
      res   <- perform_cox_analysis(bm, covs, mname, ukb_analysis_complete, "Sensitivity_CompleteCase")
      results_list[[paste("CC", bm, mname, sep = "_")]] <- res
      if (res$Note == "Success")
        cat("  ", bm, "-", mname, "OK (N=", res$N, ", HR=", res$HR,
            ", p=", formatC(res$P_value, format = "e", digits = 2), ")\n", sep = "")
      else
        cat("  ", bm, "-", mname, ": ", res$Note, "\n", sep = "")
    }
  }
}

## ---- 6.4 Sensitivity C: Fine-Gray competing risks ----
cat("\n================ Sensitivity C: Fine-Gray (ukb_analysis_fine_gray) ================\n")
covariates_fg    <- intersect(covariates_model3_main, names(ukb_analysis_fine_gray))
results_list_fg  <- list()

for (cat_key in names(target_biomarkers)) {
  cat("\n=== Category:", cat_key, "===\n")
  bms <- intersect(target_biomarkers[[cat_key]], names(ukb_analysis_fine_gray))
  for (bm in bms) {
    res <- perform_fg_analysis(bm, covariates_fg, ukb_analysis_fine_gray,
                               "Sensitivity_FineGray")
    results_list_fg[[paste("FG", bm, sep = "_")]] <- res
    if (res$Note == "Success")
      cat("  ", bm, "- Fine-Gray OK (N=", res$N, ", HR=", res$HR,
          ", p=", formatC(res$P_value, format = "e", digits = 2), ")\n", sep = "")
    else
      cat("  ", bm, "- Fine-Gray: ", res$Note, "\n", sep = "")
  }
}


# ==================== Step 7 | Combine & Annotate Results ====================

cox_results   <- do.call(rbind, results_list)
fg_results    <- do.call(rbind, results_list_fg)
final_results <- bind_rows(cox_results, fg_results)
rownames(final_results) <- NULL

# Add Category (display name)
category_map <- setNames(
  rep(names(target_biomarkers), lengths(target_biomarkers)),
  unlist(target_biomarkers)
)
final_results$Category <- category_display_names[category_map[final_results$Biomarker]]

# FDR correction within each (Analysis, Model) stratum
final_results$P_FDR <- NA_real_
for (an in unique(final_results$Analysis)) {
  for (md in unique(final_results$Model)) {
    idx <- which(
      final_results$Analysis == an &
        final_results$Model  == md &
        final_results$Note   == "Success" &
        !is.na(final_results$P_value)
    )
    if (length(idx) > 0)
      final_results$P_FDR[idx] <- p.adjust(final_results$P_value[idx], method = "fdr")
  }
}

# Format columns
final_results <- final_results %>%
  mutate(
    P_FDR_formatted = case_when(
      is.na(P_FDR)    ~ NA_character_,
      P_FDR < 0.001   ~ formatC(P_FDR, format = "e", digits = 2),
      TRUE            ~ sprintf("%.3f", P_FDR)
    ),
    HR_CI = ifelse(
      is.na(HR), NA_character_,
      paste0(HR, " (", CI_lower, "-", CI_upper, ")")
    ),
    Significance = case_when(
      is.na(P_FDR)   ~ "",
      P_FDR < 0.001  ~ "***",
      P_FDR < 0.01   ~ "**",
      P_FDR < 0.05   ~ "*",
      TRUE           ~ ""
    )
  ) %>%
  select(Analysis, Category, Biomarker, Model, N,
         HR_CI, P_value, P_FDR_formatted, Significance, Note, P_FDR) %>%
  arrange(Category, Biomarker, Analysis, Model)


# ==================== Step 8 | Save & Summarise ====================

write.csv(final_results,
          file.path(PATH_TABLE, "Sensitivity_Cox_Results.csv"),
          row.names = FALSE)
cat("\n[OK] Saved: Sensitivity_Cox_Results.csv ->", PATH_TABLE, "\n")

# Sample size check
cat("\nSample size check (successful fits):\n")
sample_sizes <- final_results %>%
  filter(Note == "Success") %>%
  group_by(Analysis, Model) %>%
  summarise(min_N = min(N), max_N = max(N), .groups = "drop")
print(sample_sizes)

# Significant results across all analyses
sig_all <- final_results %>%
  filter(Note == "Success", !is.na(P_FDR), P_FDR < 0.05) %>%
  arrange(P_FDR)

if (nrow(sig_all) > 0) {
  cat("\n=== Significant results across all analyses (FDR < 0.05) ===\n")
  print(sig_all)
} else {
  cat("\nNo significant results at FDR < 0.05\n")
}

cat("\n===== Part5_Anal_Sensitivity_MM done =====\n")
cat("Tables saved to:", PATH_TABLE, "\n")
