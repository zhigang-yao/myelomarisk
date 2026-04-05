# ============================================================
# Part 2 | Stratified Cox regression for targeted MM biomarkers
# Script type : Anal (analysis only)
# Strata      : PRS tertile, sex, age group (<65 / >=65), BMI group (<25 / >=25)
# Input       : data_processed/ukb_analysis.rds
# Output      : Part_2_Table/Cox_Stratified_MM_results.csv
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


# ==================== Step 1 | Load Data ====================

ukb_analysis <- readRDS(file.path(PATH_PROCESSED, "ukb_analysis.rds"))

cat("Analysis dataset loaded:\n")
cat("  N =",           nrow(ukb_analysis), "\n")
cat("  Incident MM =", sum(ukb_analysis$event == 1, na.rm = TRUE), "\n\n")


# ==================== Step 2 | Create Stratification Variables ====================

ukb_analysis <- ukb_analysis %>%
  mutate(
    age_group = factor(ifelse(age >= 65, ">=65", "<65"), levels = c("<65", ">=65")),
    bmi_group = factor(
      case_when(
        is.na(BMI)   ~ NA_character_,
        BMI < 25     ~ "BMI_<25",
        BMI >= 25    ~ "BMI_>=25"
      ),
      levels = c("BMI_<25", "BMI_>=25")
    )
  )

cat("Stratification variable distributions:\n")
cat("  PRS tertile:\n");  print(table(ukb_analysis$prs_tertile, useNA = "always"))
cat("  Sex:\n");          print(table(ukb_analysis$sex,         useNA = "always"))
cat("  Age group:\n");    print(table(ukb_analysis$age_group,   useNA = "always"))
cat("  BMI group:\n");    print(table(ukb_analysis$bmi_group,   useNA = "always"))
cat("\n")


# ==================== Step 3 | Define Model 3 Covariates ====================

required_base_vars      <- c("age", "sex", "ethnic", "education_college", "income", "tdi")
required_lifestyle_vars <- c("smoking", "drinking_frequency", "ipaq_activity_group", "sleep_duration_cat")
required_health_vars    <- c("BMI", "baseline_cvd", "baseline_t2d", "baseline_hypertension",
                             "family_has_cancer", "prs_tertile")
missing_indicator_vars  <- c("ipaq_activity_group_missing", "income_missing", "family_has_cancer_missing")

available_missing_indicators <- intersect(missing_indicator_vars, names(ukb_analysis))

base_covariates_model3 <- unique(c(
  intersect(required_base_vars,      names(ukb_analysis)),
  intersect(required_lifestyle_vars, names(ukb_analysis)),
  intersect(required_health_vars,    names(ukb_analysis)),
  available_missing_indicators
))

cat("Model 3 covariates (base):\n  ", paste(base_covariates_model3, collapse = ", "), "\n\n")


# ==================== Step 4 | Define Target Biomarkers ====================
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

all_biomarkers       <- unlist(target_biomarkers)
available_biomarkers <- intersect(all_biomarkers, names(ukb_analysis))
missing_biomarkers   <- setdiff(all_biomarkers,  names(ukb_analysis))

cat("Biomarker availability:\n")
cat("  Available:", paste(available_biomarkers, collapse = ", "), "\n")
if (length(missing_biomarkers) > 0)
  cat("  Not found:", paste(missing_biomarkers, collapse = ", "), "\n")
cat("\n")


# ==================== Step 5 | Interaction Test Function ====================

test_interaction <- function(biomarker, model_covariates, data, stratify_var) {

  required_vars <- c("followup_time", "event", biomarker, model_covariates, stratify_var)
  if (any(!required_vars %in% names(data))) return(NA_real_)

  base_data <- data %>%
    select(all_of(required_vars)) %>%
    filter(!is.na(followup_time), followup_time > 0,
           !is.na(event), !is.na(.data[[biomarker]]),
           !is.na(.data[[stratify_var]]))

  if (nrow(base_data) < 500 || sum(base_data$event) < 20) return(NA_real_)

  bio_sd <- sd(base_data[[biomarker]], na.rm = TRUE)
  if (is.na(bio_sd) || bio_sd == 0) return(NA_real_)

  zname <- paste0(biomarker, "_z")
  base_data[[zname]] <- scale(base_data[[biomarker]])[, 1]

  strata_numeric_map <- list(
    prs_tertile = c("T1_Low" = 1, "T2_Medium" = 2, "T3_High" = 3),
    age_group   = c("<65" = 1, ">=65" = 2),
    bmi_group   = c("BMI_<25" = 1, "BMI_>=25" = 2)
  )

  if (stratify_var %in% names(strata_numeric_map)) {
    base_data$strata_numeric <- strata_numeric_map[[stratify_var]][
      as.character(base_data[[stratify_var]])
    ]
  } else {
    base_data$strata_numeric <- as.numeric(factor(base_data[[stratify_var]]))
  }

  tryCatch({
    fml <- paste0(
      "Surv(followup_time, event) ~ ", zname,
      " + strata_numeric + ", zname, ":strata_numeric",
      if (length(model_covariates) > 0) paste0(" + ", paste(model_covariates, collapse = " + ")) else ""
    )
    fit   <- coxph(as.formula(fml), data = base_data)
    smry  <- summary(fit)
    iterm <- paste0(zname, ":strata_numeric")

    if (iterm %in% rownames(smry$coefficients)) {
      smry$coefficients[iterm, "Pr(>|z|)"]
    } else {
      NA_real_
    }
  }, error = function(e) NA_real_)
}


# ==================== Step 6 | Stratified Cox Function ====================

perform_stratified_cox <- function(biomarker, model_covariates, data,
                                   stratify_var, strata_levels, analysis_name) {

  required_vars <- c("followup_time", "event", biomarker, model_covariates, stratify_var)
  missing_in_data <- setdiff(required_vars, names(data))
  if (length(missing_in_data) > 0) {
    return(data.frame(
      Analysis = analysis_name, Biomarker = biomarker, Stratum = NA,
      N = NA, Events = NA, HR = NA, CI_lower = NA, CI_upper = NA,
      P_value = NA, P_interaction = NA,
      Note = paste("Missing vars:", paste(missing_in_data, collapse = ","))
    ))
  }

  base_data <- data %>%
    select(all_of(required_vars)) %>%
    filter(!is.na(followup_time), followup_time > 0,
           !is.na(event), !is.na(.data[[biomarker]]),
           !is.na(.data[[stratify_var]]))

  if (nrow(base_data) < 300) {
    return(data.frame(
      Analysis = analysis_name, Biomarker = biomarker, Stratum = "All",
      N = nrow(base_data), Events = sum(base_data$event),
      HR = NA, CI_lower = NA, CI_upper = NA, P_value = NA, P_interaction = NA,
      Note = "Total sample too small"
    ))
  }

  bio_sd <- sd(base_data[[biomarker]], na.rm = TRUE)
  if (is.na(bio_sd) || bio_sd == 0) {
    return(data.frame(
      Analysis = analysis_name, Biomarker = biomarker, Stratum = "All",
      N = nrow(base_data), Events = sum(base_data$event),
      HR = NA, CI_lower = NA, CI_upper = NA, P_value = NA, P_interaction = NA,
      Note = "No variation"
    ))
  }

  zname <- paste0(biomarker, "_z")
  base_data[[zname]] <- scale(base_data[[biomarker]])[, 1]

  # Drop collinear covariate when stratifying
  adj_covariates <- switch(stratify_var,
    sex       = setdiff(model_covariates, "sex"),
    age_group = setdiff(model_covariates, "age"),
    bmi_group = setdiff(model_covariates, "BMI"),
    model_covariates
  )

  p_int <- test_interaction(biomarker, adj_covariates, data, stratify_var)

  results_list <- lapply(strata_levels, function(stratum) {
    sd <- base_data %>% filter(.data[[stratify_var]] == stratum)

    if (nrow(sd) < 50 || sum(sd$event) < 3) {
      return(data.frame(
        Analysis = analysis_name, Biomarker = biomarker, Stratum = stratum,
        N = nrow(sd), Events = sum(sd$event),
        HR = NA, CI_lower = NA, CI_upper = NA, P_value = NA, P_interaction = p_int,
        Note = "Insufficient sample/events in stratum"
      ))
    }

    tryCatch({
      fml <- paste0(
        "Surv(followup_time, event) ~ ", zname,
        if (length(adj_covariates) > 0) paste0(" + ", paste(adj_covariates, collapse = " + ")) else ""
      )
      fit  <- coxph(as.formula(fml), data = sd)
      smry <- summary(fit)

      if (!zname %in% rownames(smry$coefficients)) {
        return(data.frame(
          Analysis = analysis_name, Biomarker = biomarker, Stratum = stratum,
          N = nrow(sd), Events = sum(sd$event),
          HR = NA, CI_lower = NA, CI_upper = NA, P_value = NA, P_interaction = p_int,
          Note = "Coefficient not found"
        ))
      }

      beta <- smry$coefficients[zname, "coef"]
      se   <- smry$coefficients[zname, "se(coef)"]
      pv   <- smry$coefficients[zname, "Pr(>|z|)"]

      data.frame(
        Analysis = analysis_name, Biomarker = biomarker, Stratum = stratum,
        N = nrow(sd), Events = sum(sd$event),
        HR      = round(exp(beta), 3),
        CI_lower = round(exp(beta - 1.96 * se), 3),
        CI_upper = round(exp(beta + 1.96 * se), 3),
        P_value = pv, P_interaction = p_int,
        Note = "Success"
      )
    }, error = function(e) {
      data.frame(
        Analysis = analysis_name, Biomarker = biomarker, Stratum = stratum,
        N = nrow(sd), Events = sum(sd$event),
        HR = NA, CI_lower = NA, CI_upper = NA, P_value = NA, P_interaction = p_int,
        Note = paste("Error:", substr(e$message, 1, 60))
      )
    })
  })

  do.call(rbind, results_list)
}


# ==================== Step 7 | Run All Stratified Analyses ====================

stratified_analyses <- list(
  list(var = "prs_tertile", levels = c("T1_Low", "T2_Medium", "T3_High"), name = "PRS_Stratified"),
  list(var = "sex",         levels = sort(unique(na.omit(ukb_analysis$sex))),  name = "Sex_Stratified"),
  list(var = "age_group",   levels = c("<65", ">=65"),                          name = "Age_Stratified"),
  list(var = "bmi_group",   levels = c("BMI_<25", "BMI_>=25"),                  name = "BMI_Stratified")
)

all_results <- list()

for (analysis in stratified_analyses) {
  cat("===", analysis$name, "===\n")

  for (category in names(target_biomarkers)) {
    bios <- intersect(target_biomarkers[[category]], names(ukb_analysis))

    for (bio in bios) {
      cat("  ", bio, "\n")
      result <- perform_stratified_cox(
        bio, base_covariates_model3, ukb_analysis,
        analysis$var, analysis$levels, analysis$name
      )

      for (i in seq_len(nrow(result))) {
        r <- result[i, ]
        if (r$Note == "Success") {
          cat("    ", r$Stratum, ": HR =", r$HR,
              "(", r$CI_lower, "-", r$CI_upper, ")",
              "p =", formatC(r$P_value, format = "e", digits = 2), "\n")
        }
      }

      all_results[[paste(analysis$name, bio, sep = "_")]] <- result
    }
  }
  cat("\n")
}


# ==================== Step 8 | Compile, FDR-Correct & Save ====================

final_results <- do.call(rbind, all_results)
rownames(final_results) <- NULL

## -------------------- Step 8.1 | Add Category --------------------
category_map <- unlist(lapply(names(target_biomarkers), function(cat) {
  setNames(rep(cat, length(target_biomarkers[[cat]])), target_biomarkers[[cat]])
}))
final_results$Category <- category_map[final_results$Biomarker]

## -------------------- Step 8.2 | FDR — main effects (per analysis x stratum) --------------------
final_results$P_FDR <- NA_real_

for (an in unique(final_results$Analysis)) {
  for (st in unique(final_results$Stratum[final_results$Analysis == an])) {
    idx <- which(final_results$Analysis == an & final_results$Stratum == st &
                 final_results$Note == "Success" & !is.na(final_results$P_value))
    if (length(idx) > 0)
      final_results$P_FDR[idx] <- p.adjust(final_results$P_value[idx], method = "fdr")
  }
}

## -------------------- Step 8.3 | FDR — interaction p-values (per analysis) --------------------
final_results$P_interaction_FDR <- NA_real_

for (an in unique(final_results$Analysis)) {
  int_tbl <- final_results %>%
    filter(Analysis == an, !is.na(P_interaction)) %>%
    group_by(Biomarker) %>%
    slice(1) %>%
    ungroup()

  if (nrow(int_tbl) > 0) {
    fdr_vals <- p.adjust(int_tbl$P_interaction, method = "fdr")
    names(fdr_vals) <- paste(int_tbl$Analysis, int_tbl$Biomarker, sep = "___")

    for (i in seq_len(nrow(final_results))) {
      key <- paste(final_results$Analysis[i], final_results$Biomarker[i], sep = "___")
      if (!is.na(final_results$P_interaction[i]) && key %in% names(fdr_vals))
        final_results$P_interaction_FDR[i] <- fdr_vals[key]
    }
  }
}

## -------------------- Step 8.4 | Formatting --------------------
final_results <- final_results %>%
  mutate(
    HR_CI = ifelse(is.na(HR), "N/A",
                   paste0(HR, " (", CI_lower, "-", CI_upper, ")")),
    P_FDR_fmt = case_when(
      is.na(P_FDR)  ~ NA_character_,
      P_FDR < 0.001 ~ formatC(P_FDR, format = "e", digits = 2),
      TRUE          ~ sprintf("%.3f", P_FDR)
    ),
    P_int_fmt = case_when(
      is.na(P_interaction)  ~ NA_character_,
      P_interaction < 0.001 ~ formatC(P_interaction, format = "e", digits = 2),
      TRUE                  ~ sprintf("%.3f", P_interaction)
    ),
    P_int_FDR_fmt = case_when(
      is.na(P_interaction_FDR)  ~ NA_character_,
      P_interaction_FDR < 0.001 ~ formatC(P_interaction_FDR, format = "e", digits = 2),
      TRUE                      ~ sprintf("%.3f", P_interaction_FDR)
    ),
    Sig_main = case_when(
      is.na(P_FDR)  ~ "",
      P_FDR < 0.001 ~ "***",
      P_FDR < 0.01  ~ "**",
      P_FDR < 0.05  ~ "*",
      TRUE          ~ ""
    ),
    Sig_interaction = case_when(
      is.na(P_interaction_FDR)  ~ "",
      P_interaction_FDR < 0.001 ~ "***",
      P_interaction_FDR < 0.01  ~ "**",
      P_interaction_FDR < 0.05  ~ "*",
      TRUE                      ~ ""
    )
  ) %>%
  select(Analysis, Category, Biomarker, Stratum, N, Events,
         HR_CI, P_FDR_fmt, Sig_main,
         P_int_fmt, P_int_FDR_fmt, Sig_interaction,
         Note) %>%
  arrange(Analysis, Category, Biomarker, Stratum)

## -------------------- Step 8.5 | Save --------------------
write.csv(
  final_results,
  file.path(PATH_TABLE, "Cox_Stratified_MM_results.csv"),
  row.names = FALSE
)
cat("[OK] Saved: Cox_Stratified_MM_results.csv ->", PATH_TABLE, "\n\n")

## -------------------- Step 8.6 | Print Summaries --------------------
sig_main <- final_results %>%
  filter(Note == "Success", Sig_main != "") %>%
  arrange(Analysis, Category, Biomarker, Stratum)

if (nrow(sig_main) > 0) {
  cat("Significant main effects (FDR < 0.05):\n")
  print(sig_main)
} else {
  cat("No significant main effects (FDR < 0.05).\n")
}

sig_int <- final_results %>%
  filter(!is.na(P_int_FDR_fmt), Sig_interaction != "") %>%
  group_by(Analysis, Biomarker) %>%
  slice(1) %>%
  ungroup() %>%
  select(Analysis, Category, Biomarker, P_int_fmt, P_int_FDR_fmt, Sig_interaction)

if (nrow(sig_int) > 0) {
  cat("\nSignificant interactions (FDR < 0.05):\n")
  print(sig_int)
} else {
  cat("\nNo significant interactions (FDR < 0.05).\n")
}
