# ============================================================
# Part 2 | Targeted Cox regression for MM — pre-specified biomarker categories
# Script type : Anal (analysis only — no visualization)
# Input       : data_processed/ukb_analysis.rds
# Output      : Part_2_Table/Cox_Targeted_MM_results.csv
# Note        : This script analyses a fixed set of biomarkers (target_biomarkers).
#               For the full biomarker-wide scan, see Anal_PheWAS_Cox_MM.R.
# ============================================================


# ==================== Step 0 | Preparation ====================

## -------------------- Step 0.1 | Set Working Directory --------------------
setwd("C:/Users/l1243/Desktop/Collaborative Projects A/Claude Code MM/Part2_PheWAS_and_Cox")

## -------------------- Step 0.2 | Path Definitions --------------------
PATH_PROCESSED <- "../data_processed"
PATH_TABLE     <- "Part_2_Table"

dir.create(PATH_TABLE, showWarnings = FALSE, recursive = TRUE)

## -------------------- Step 0.3 | Load Packages --------------------
suppressPackageStartupMessages({
  library(survival)
  library(dplyr)
})


# ==================== Step 1 | Load Processed Data ====================

ukb_analysis <- readRDS(file.path(PATH_PROCESSED, "ukb_analysis.rds"))

cat("Analysis dataset loaded:\n")
cat("  N =",           nrow(ukb_analysis), "\n")
cat("  Incident MM =", sum(ukb_analysis$event == 1, na.rm = TRUE), "\n\n")


# ==================== Step 2 | Check Covariate Availability ====================

required_base_vars      <- c("age", "sex", "ethnic", "education_college", "income", "tdi")
required_lifestyle_vars <- c("smoking", "drinking_frequency", "ipaq_activity_group", "sleep_duration_cat")
required_health_vars    <- c("BMI", "baseline_cvd", "baseline_t2d", "baseline_hypertension",
                             "family_has_cancer", "prs_tertile")
missing_indicator_vars  <- c("ipaq_activity_group_missing", "income_missing", "family_has_cancer_missing")

all_potential_vars <- c(required_base_vars, required_lifestyle_vars,
                        required_health_vars, missing_indicator_vars)

available_vars <- intersect(all_potential_vars, names(ukb_analysis))
missing_vars   <- setdiff(all_potential_vars,  names(ukb_analysis))

cat("Covariate availability check:\n")
cat("  Available:", paste(available_vars, collapse = ", "), "\n")
if (length(missing_vars) > 0) {
  cat("  Not found:", paste(missing_vars, collapse = ", "), "\n")
}
cat("\n")


# ==================== Step 3 | Define Model Covariates ====================

## -------------------- Step 3.1 | Base Variable Sets --------------------
covariates_model1 <- intersect(required_base_vars,      names(ukb_analysis))
lifestyle_vars    <- intersect(required_lifestyle_vars,  names(ukb_analysis))
health_vars       <- intersect(required_health_vars,     names(ukb_analysis))

covariates_model2 <- c(covariates_model1, lifestyle_vars)
covariates_model3 <- c(covariates_model2, health_vars)

## -------------------- Step 3.2 | Missing Indicators (if created in Part 1) --------------------
available_ind_m1 <- intersect(c("income_missing"),                    names(ukb_analysis))
available_ind_m2 <- intersect(c("income_missing",
                                 "ipaq_activity_group_missing"),       names(ukb_analysis))
available_ind_m3 <- intersect(c("income_missing",
                                 "ipaq_activity_group_missing",
                                 "family_has_cancer_missing"),         names(ukb_analysis))

covariates_model1 <- unique(c(covariates_model1, available_ind_m1))
covariates_model2 <- unique(c(covariates_model2, available_ind_m2))
covariates_model3 <- unique(c(covariates_model3, available_ind_m3))

cat("Model covariates:\n")
cat("  Model 1:", paste(covariates_model1, collapse = ", "), "\n")
cat("  Model 2:", paste(covariates_model2, collapse = ", "), "\n")
cat("  Model 3:", paste(covariates_model3, collapse = ", "), "\n\n")


# ==================== Step 4 | Define Target Biomarkers ====================
# Pre-specified biomarker categories for this targeted analysis.
# For corrected_calcium / albumin_globulin_ratio, derived in Part 1.

target_biomarkers <- list(
  "Inflammation" = c(
    "white_blood_cell_count",
    "neutrophil_count",
    "neutrophil_percentage",
    "lymphocyte_percentage",
    "monocyte_count",
    "eosinophil_count"
  ),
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
  "Protein Metabolism" = c(
    "total_protein",
    "albumin",
    "albumin_globulin_ratio"
  ),
  "Kidney" = c(
    "cystatin_c"
  ),
  "Others" = c(
    "corrected_calcium"
  )
)

## -------------------- Step 4.1 | Biomarker Availability Check --------------------
all_target_biomarkers      <- unlist(target_biomarkers)
available_target_biomarkers <- intersect(all_target_biomarkers, names(ukb_analysis))
missing_target_biomarkers   <- setdiff(all_target_biomarkers,  names(ukb_analysis))

cat("Target biomarker availability:\n")
cat("  Available:", paste(available_target_biomarkers, collapse = ", "), "\n")
if (length(missing_target_biomarkers) > 0) {
  cat("  Not found:", paste(missing_target_biomarkers, collapse = ", "), "\n")
}
cat("\n")


# ==================== Step 5 | Cox Regression Function ====================

perform_cox_analysis <- function(biomarker, model_covariates, model_name, data) {

  required_vars <- c("followup_time", "event", biomarker, model_covariates)
  missing_in_data <- setdiff(required_vars, names(data))

  if (length(missing_in_data) > 0) {
    return(data.frame(
      Biomarker = biomarker, Model = model_name, N = NA,
      HR = NA, CI_lower = NA, CI_upper = NA, P_value = NA,
      Note = paste("Missing vars:", paste(missing_in_data, collapse = ","))
    ))
  }

  analysis_data <- data %>%
    select(all_of(required_vars)) %>%
    filter(!is.na(followup_time), followup_time > 0,
           !is.na(event), !is.na(.data[[biomarker]]))

  if (nrow(analysis_data) < 1000) {
    return(data.frame(
      Biomarker = biomarker, Model = model_name, N = nrow(analysis_data),
      HR = NA, CI_lower = NA, CI_upper = NA, P_value = NA,
      Note = "Sample too small"
    ))
  }

  if (sum(analysis_data$event == 1) < 10) {
    return(data.frame(
      Biomarker = biomarker, Model = model_name, N = nrow(analysis_data),
      HR = NA, CI_lower = NA, CI_upper = NA, P_value = NA,
      Note = "Events too few"
    ))
  }

  tryCatch({
    bio_sd <- sd(analysis_data[[biomarker]], na.rm = TRUE)

    if (is.na(bio_sd) || bio_sd == 0) {
      return(data.frame(
        Biomarker = biomarker, Model = model_name, N = nrow(analysis_data),
        HR = NA, CI_lower = NA, CI_upper = NA, P_value = NA,
        Note = "No variation"
      ))
    }

    zname <- paste0(biomarker, "_zscore")
    analysis_data[[zname]] <- scale(analysis_data[[biomarker]])[, 1]

    formula_str <- paste0(
      "Surv(followup_time, event) ~ ", zname,
      " + ", paste(model_covariates, collapse = " + ")
    )
    fit     <- coxph(as.formula(formula_str), data = analysis_data)
    smry    <- summary(fit)

    if (!zname %in% rownames(smry$coefficients)) {
      return(data.frame(
        Biomarker = biomarker, Model = model_name, N = nrow(analysis_data),
        HR = NA, CI_lower = NA, CI_upper = NA, P_value = NA,
        Note = "Coefficient not found"
      ))
    }

    hr      <- smry$coefficients[zname, "exp(coef)"]
    se      <- smry$coefficients[zname, "se(coef)"]
    p_value <- smry$coefficients[zname, "Pr(>|z|)"]

    data.frame(
      Biomarker = biomarker,
      Model     = model_name,
      N         = nrow(analysis_data),
      HR        = round(hr, 3),
      CI_lower  = round(exp(log(hr) - 1.96 * se), 3),
      CI_upper  = round(exp(log(hr) + 1.96 * se), 3),
      P_value   = p_value,
      Note      = "Success"
    )

  }, error = function(e) {
    data.frame(
      Biomarker = biomarker, Model = model_name, N = nrow(analysis_data),
      HR = NA, CI_lower = NA, CI_upper = NA, P_value = NA,
      Note = paste("Error:", substr(e$message, 1, 60))
    )
  })
}


# ==================== Step 6 | Run Cox Models ====================

results_list <- list()
total_categories     <- length(target_biomarkers)
completed_categories <- 0

for (category in names(target_biomarkers)) {
  cat("=== Category:", category, "===\n")

  bios_in_category <- intersect(target_biomarkers[[category]], names(ukb_analysis))

  for (biomarker in bios_in_category) {

    for (i in seq_along(c("Model 1", "Model 2", "Model 3"))) {
      model_name <- c("Model 1", "Model 2", "Model 3")[i]
      covs       <- list(covariates_model1, covariates_model2, covariates_model3)[[i]]

      cat("  ", biomarker, "-", model_name, ": ")
      result <- perform_cox_analysis(biomarker, covs, model_name, ukb_analysis)
      results_list[[paste(biomarker, model_name)]] <- result

      if (result$Note == "Success") {
        cat("OK (N =", result$N, ", HR =", result$HR,
            ", p =", formatC(result$P_value, format = "e", digits = 2), ")\n")
      } else {
        cat(result$Note, "\n")
      }
    }
  }

  completed_categories <- completed_categories + 1
  cat("  [", completed_categories, "/", total_categories, "categories done]\n\n")
}


# ==================== Step 7 | Compile & Annotate Results ====================

final_results <- do.call(rbind, results_list)
rownames(final_results) <- NULL

## -------------------- Step 7.1 | Add Category Column --------------------
category_map <- unlist(lapply(names(target_biomarkers), function(cat) {
  setNames(rep(cat, length(target_biomarkers[[cat]])), target_biomarkers[[cat]])
}))
final_results$Category <- category_map[final_results$Biomarker]

## -------------------- Step 7.2 | FDR Correction (within each model) --------------------
final_results$P_FDR <- NA_real_

for (model_name in c("Model 1", "Model 2", "Model 3")) {
  idx <- which(final_results$Model == model_name &
               final_results$Note  == "Success"  &
               !is.na(final_results$P_value))
  if (length(idx) > 0) {
    final_results$P_FDR[idx] <- p.adjust(final_results$P_value[idx], method = "fdr")
  }
}

## -------------------- Step 7.3 | Formatting --------------------
final_results <- final_results %>%
  mutate(
    HR_CI = ifelse(
      is.na(HR),
      NA_character_,
      paste0(HR, " (", CI_lower, "-", CI_upper, ")")
    ),
    P_FDR_fmt = case_when(
      is.na(P_FDR)    ~ NA_character_,
      P_FDR < 0.001   ~ formatC(P_FDR, format = "e", digits = 2),
      TRUE            ~ sprintf("%.3f", P_FDR)
    ),
    Significance = case_when(
      is.na(P_FDR)  ~ "",
      P_FDR < 0.001 ~ "***",
      P_FDR < 0.01  ~ "**",
      P_FDR < 0.05  ~ "*",
      TRUE          ~ ""
    )
  ) %>%
  select(Category, Biomarker, Model, N, HR_CI, P_FDR_fmt, Significance, Note, P_FDR) %>%
  arrange(Category, Biomarker, Model)


# ==================== Step 8 | Save & Summarise ====================

write.csv(
  final_results,
  file.path(PATH_TABLE, "Cox_Targeted_MM_results.csv"),
  row.names = FALSE
)
cat("[OK] Saved: Cox_Targeted_MM_results.csv ->", PATH_TABLE, "\n\n")

## -------------------- Step 8.1 | Sample Size Consistency Check --------------------
cat("Sample size check:\n")
print(
  final_results %>%
    filter(Note == "Success") %>%
    group_by(Model) %>%
    summarise(unique_N = length(unique(N)), min_N = min(N), max_N = max(N), .groups = "drop")
)
cat("\n")

## -------------------- Step 8.2 | Significant Results (FDR < 0.05) --------------------
sig_results <- final_results %>%
  filter(Note == "Success", !is.na(P_FDR), P_FDR < 0.05) %>%
  arrange(P_FDR)

if (nrow(sig_results) > 0) {
  cat("Significant results (FDR < 0.05):\n")
  print(sig_results)
} else {
  cat("No biomarkers reach FDR < 0.05 in this targeted analysis.\n")
}
