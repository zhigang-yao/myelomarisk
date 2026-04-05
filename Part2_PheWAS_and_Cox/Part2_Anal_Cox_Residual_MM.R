# ============================================================
# Part 2 | Residual biomarker Cox analysis — removing genetic (PRS) influence
# Script type : Anal (analysis only)
# Analysis 1  : Linear regression  biomarker ~ PRS
# Analysis 2  : Cox regression     MM risk ~ residual(biomarker | PRS)
# Input       : data_processed/ukb_analysis.rds
# Output      : Part_2_Table/Cox_Residual_Analysis1_PRS_Biomarker.csv
#               Part_2_Table/Cox_Residual_Analysis2_Residual_Cox.csv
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
  library(broom)
})


# ==================== Step 1 | Load Data ====================
# prs_sum_std is already included in ukb_analysis (created in Part 1)

ukb_analysis <- readRDS(file.path(PATH_PROCESSED, "ukb_analysis.rds"))

cat("Analysis dataset loaded:\n")
cat("  N =",           nrow(ukb_analysis), "\n")
cat("  Incident MM =", sum(ukb_analysis$event == 1, na.rm = TRUE), "\n")

if (!"prs_sum_std" %in% names(ukb_analysis))
  stop("prs_sum_std not found in ukb_analysis. Check Part 1 output.")

cat("  prs_sum_std: available\n\n")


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

category_map <- unlist(lapply(names(target_biomarkers), function(cat) {
  setNames(rep(cat, length(target_biomarkers[[cat]])), target_biomarkers[[cat]])
}))

all_biomarkers       <- unlist(target_biomarkers)
available_biomarkers <- intersect(all_biomarkers, names(ukb_analysis))
missing_biomarkers   <- setdiff(all_biomarkers,  names(ukb_analysis))

cat("Biomarker availability:\n")
cat("  Available (", length(available_biomarkers), "):", paste(available_biomarkers, collapse = ", "), "\n")
if (length(missing_biomarkers) > 0)
  cat("  Not found:", paste(missing_biomarkers, collapse = ", "), "\n")
cat("\n")


# ==================== Step 3 | Analysis 1 — Linear Regression: biomarker ~ PRS ====================

cat("===== Analysis 1: PRS -> Biomarker (linear regression) =====\n")

perform_prs_biomarker_regression <- function(biomarker, data) {

  required_vars <- c("prs_sum_std", biomarker)
  if (any(!required_vars %in% names(data))) {
    return(data.frame(
      Biomarker = biomarker, N = NA,
      Beta = NA, CI_lower = NA, CI_upper = NA, P_value = NA, R_squared = NA,
      Note = paste("Missing:", paste(setdiff(required_vars, names(data)), collapse = ","))
    ))
  }

  ad <- data %>%
    select(all_of(required_vars)) %>%
    filter(!is.na(prs_sum_std), !is.na(.data[[biomarker]]))

  if (nrow(ad) < 1000)
    return(data.frame(Biomarker = biomarker, N = nrow(ad),
                      Beta = NA, CI_lower = NA, CI_upper = NA, P_value = NA, R_squared = NA,
                      Note = "Sample too small"))

  bio_sd <- sd(ad[[biomarker]], na.rm = TRUE)
  if (is.na(bio_sd) || bio_sd == 0)
    return(data.frame(Biomarker = biomarker, N = nrow(ad),
                      Beta = NA, CI_lower = NA, CI_upper = NA, P_value = NA, R_squared = NA,
                      Note = "No variation"))

  tryCatch({
    fit  <- lm(as.formula(paste(biomarker, "~ prs_sum_std")), data = ad)
    smry <- summary(fit)
    td   <- tidy(fit)
    row  <- td[td$term == "prs_sum_std", ]

    if (nrow(row) == 0)
      return(data.frame(Biomarker = biomarker, N = nrow(ad),
                        Beta = NA, CI_lower = NA, CI_upper = NA, P_value = NA, R_squared = NA,
                        Note = "PRS coefficient not found"))

    beta <- row$estimate
    se   <- row$std.error

    data.frame(
      Biomarker  = biomarker,
      N          = nrow(ad),
      Beta       = round(beta, 4),
      CI_lower   = round(beta - 1.96 * se, 4),
      CI_upper   = round(beta + 1.96 * se, 4),
      P_value    = row$p.value,
      R_squared  = round(smry$r.squared, 4),
      Note       = "Success"
    )
  }, error = function(e) {
    data.frame(Biomarker = biomarker, N = nrow(ad),
               Beta = NA, CI_lower = NA, CI_upper = NA, P_value = NA, R_squared = NA,
               Note = paste("Error:", substr(e$message, 1, 60)))
  })
}

prs_reg_list <- lapply(available_biomarkers, function(bio) {
  cat("  ", bio, ": ")
  res <- perform_prs_biomarker_regression(bio, ukb_analysis)
  if (res$Note == "Success") {
    cat("Beta =", res$Beta, "  R2 =", res$R_squared,
        "  p =", formatC(res$P_value, format = "e", digits = 2), "\n")
  } else {
    cat(res$Note, "\n")
  }
  res
})

analysis1_results <- do.call(rbind, prs_reg_list)
rownames(analysis1_results) <- NULL
analysis1_results$Category <- category_map[analysis1_results$Biomarker]

## -------------------- Step 3.1 | FDR for Analysis 1 --------------------
idx1 <- which(analysis1_results$Note == "Success" & !is.na(analysis1_results$P_value))
analysis1_results$P_FDR <- NA_real_
if (length(idx1) > 0)
  analysis1_results$P_FDR[idx1] <- p.adjust(analysis1_results$P_value[idx1], method = "fdr")

analysis1_results <- analysis1_results %>%
  mutate(
    Beta_CI = ifelse(is.na(Beta), "N/A",
                     paste0(Beta, " (", CI_lower, " to ", CI_upper, ")")),
    P_FDR_fmt = case_when(
      is.na(P_FDR)  ~ NA_character_,
      P_FDR < 0.001 ~ formatC(P_FDR, format = "e", digits = 2),
      TRUE          ~ sprintf("%.3f", P_FDR)
    ),
    Sig = case_when(
      is.na(P_FDR)  ~ "",
      P_FDR < 0.001 ~ "***",
      P_FDR < 0.01  ~ "**",
      P_FDR < 0.05  ~ "*",
      TRUE          ~ ""
    )
  ) %>%
  select(Category, Biomarker, N, Beta_CI, R_squared, P_FDR_fmt, Sig, Note) %>%
  arrange(Category, Biomarker)

write.csv(
  analysis1_results,
  file.path(PATH_TABLE, "Cox_Residual_Analysis1_PRS_Biomarker.csv"),
  row.names = FALSE
)
cat("\n[OK] Saved: Cox_Residual_Analysis1_PRS_Biomarker.csv ->", PATH_TABLE, "\n\n")


# ==================== Step 4 | Compute Residuals & Append to Dataset ====================

cat("===== Computing biomarker residuals (biomarker | PRS) =====\n")

successful_biomarkers <- analysis1_results$Biomarker[analysis1_results$Note == "Success"]

for (bio in successful_biomarkers) {
  temp <- ukb_analysis %>%
    select(f.eid, prs_sum_std, all_of(bio)) %>%
    filter(!is.na(prs_sum_std), !is.na(.data[[bio]]))

  fit  <- lm(as.formula(paste(bio, "~ prs_sum_std")), data = temp)
  temp$resid <- residuals(fit)

  resid_col <- paste0(bio, "_residual")
  ukb_analysis <- ukb_analysis %>%
    left_join(temp %>% select(f.eid, resid) %>% rename(!!resid_col := resid),
              by = "f.eid")

  cat("  Created:", resid_col, "\n")
}

cat("Residuals created for", length(successful_biomarkers), "biomarkers.\n\n")


# ==================== Step 5 | Define Model 3 Covariates (no PRS) ====================
# PRS is deliberately excluded — we are modelling PRS-independent biomarker effects

covariates_no_prs <- unique(c(
  intersect(c("age", "sex", "ethnic", "education_college", "income", "tdi"),
            names(ukb_analysis)),
  intersect(c("smoking", "drinking_frequency", "ipaq_activity_group", "sleep_duration_cat"),
            names(ukb_analysis)),
  intersect(c("BMI", "baseline_cvd", "baseline_t2d", "baseline_hypertension", "family_has_cancer"),
            names(ukb_analysis)),
  intersect(c("income_missing", "ipaq_activity_group_missing", "family_has_cancer_missing"),
            names(ukb_analysis))
))

cat("Cox covariates (PRS excluded):\n  ", paste(covariates_no_prs, collapse = ", "), "\n\n")


# ==================== Step 6 | Analysis 2 — Cox: MM ~ residual biomarker ====================

cat("===== Analysis 2: Residual biomarker -> MM risk (Cox) =====\n")

perform_residual_cox <- function(resid_col, model_covariates, data) {

  required_vars <- c("followup_time", "event", resid_col, model_covariates)
  missing_in_data <- setdiff(required_vars, names(data))
  if (length(missing_in_data) > 0)
    return(data.frame(
      Biomarker_Residual = resid_col, N = NA, Events = NA,
      HR = NA, CI_lower = NA, CI_upper = NA, P_value = NA,
      Note = paste("Missing:", paste(missing_in_data, collapse = ","))
    ))

  ad <- data %>%
    select(all_of(required_vars)) %>%
    filter(!is.na(followup_time), followup_time > 0,
           !is.na(event), !is.na(.data[[resid_col]]))

  n_events <- sum(ad$event == 1)

  if (nrow(ad) < 1000)
    return(data.frame(Biomarker_Residual = resid_col, N = nrow(ad), Events = n_events,
                      HR = NA, CI_lower = NA, CI_upper = NA, P_value = NA,
                      Note = "Sample too small"))

  if (n_events < 10)
    return(data.frame(Biomarker_Residual = resid_col, N = nrow(ad), Events = n_events,
                      HR = NA, CI_lower = NA, CI_upper = NA, P_value = NA,
                      Note = "Events too few"))

  res_sd <- sd(ad[[resid_col]], na.rm = TRUE)
  if (is.na(res_sd) || res_sd == 0)
    return(data.frame(Biomarker_Residual = resid_col, N = nrow(ad), Events = n_events,
                      HR = NA, CI_lower = NA, CI_upper = NA, P_value = NA,
                      Note = "No variation in residual"))

  zname <- paste0(resid_col, "_z")
  ad[[zname]] <- scale(ad[[resid_col]])[, 1]

  tryCatch({
    fml <- paste0(
      "Surv(followup_time, event) ~ ", zname,
      " + ", paste(model_covariates, collapse = " + ")
    )
    fit  <- coxph(as.formula(fml), data = ad)
    smry <- summary(fit)

    if (!zname %in% rownames(smry$coefficients))
      return(data.frame(Biomarker_Residual = resid_col, N = nrow(ad), Events = n_events,
                        HR = NA, CI_lower = NA, CI_upper = NA, P_value = NA,
                        Note = "Coefficient not found"))

    beta <- smry$coefficients[zname, "coef"]
    se   <- smry$coefficients[zname, "se(coef)"]
    pv   <- smry$coefficients[zname, "Pr(>|z|)"]

    data.frame(
      Biomarker_Residual = resid_col,
      N        = nrow(ad),
      Events   = n_events,
      HR       = round(exp(beta), 3),
      CI_lower = round(exp(beta - 1.96 * se), 3),
      CI_upper = round(exp(beta + 1.96 * se), 3),
      P_value  = pv,
      Note     = "Success"
    )
  }, error = function(e) {
    data.frame(Biomarker_Residual = resid_col, N = nrow(ad), Events = n_events,
               HR = NA, CI_lower = NA, CI_upper = NA, P_value = NA,
               Note = paste("Error:", substr(e$message, 1, 60)))
  })
}

residual_cols <- paste0(successful_biomarkers, "_residual")

residual_list <- lapply(residual_cols, function(rc) {
  orig <- sub("_residual$", "", rc)
  cat("  ", orig, "(residual): ")
  res <- perform_residual_cox(rc, covariates_no_prs, ukb_analysis)
  res$Original_Biomarker <- orig
  if (res$Note == "Success") {
    cat("HR =", res$HR, "(", res$CI_lower, "-", res$CI_upper, ")",
        "p =", formatC(res$P_value, format = "e", digits = 2), "\n")
  } else {
    cat(res$Note, "\n")
  }
  res
})

analysis2_results <- do.call(rbind, residual_list)
rownames(analysis2_results) <- NULL
analysis2_results$Category <- category_map[analysis2_results$Original_Biomarker]

## -------------------- Step 6.1 | FDR for Analysis 2 --------------------
idx2 <- which(analysis2_results$Note == "Success" & !is.na(analysis2_results$P_value))
analysis2_results$P_FDR <- NA_real_
if (length(idx2) > 0)
  analysis2_results$P_FDR[idx2] <- p.adjust(analysis2_results$P_value[idx2], method = "fdr")

analysis2_results <- analysis2_results %>%
  mutate(
    HR_CI = ifelse(is.na(HR), "N/A",
                   paste0(HR, " (", CI_lower, "-", CI_upper, ")")),
    P_FDR_fmt = case_when(
      is.na(P_FDR)  ~ NA_character_,
      P_FDR < 0.001 ~ formatC(P_FDR, format = "e", digits = 2),
      TRUE          ~ sprintf("%.3f", P_FDR)
    ),
    Sig = case_when(
      is.na(P_FDR)  ~ "",
      P_FDR < 0.001 ~ "***",
      P_FDR < 0.01  ~ "**",
      P_FDR < 0.05  ~ "*",
      TRUE          ~ ""
    )
  ) %>%
  select(Category, Original_Biomarker, N, Events, HR_CI, P_FDR_fmt, Sig, Note) %>%
  arrange(Category, Original_Biomarker)

write.csv(
  analysis2_results,
  file.path(PATH_TABLE, "Cox_Residual_Analysis2_Residual_Cox.csv"),
  row.names = FALSE
)
cat("\n[OK] Saved: Cox_Residual_Analysis2_Residual_Cox.csv ->", PATH_TABLE, "\n\n")


# ==================== Step 7 | Print Summary ====================

cat("===== Analysis 1 results (PRS -> Biomarker) =====\n")
print(analysis1_results %>% filter(Note == "Success"))

cat("\n===== Analysis 2 results (residual biomarker -> MM risk) =====\n")
print(analysis2_results %>% filter(Note == "Success"))

sig1 <- analysis1_results %>% filter(Note == "Success", Sig != "")
sig2 <- analysis2_results %>% filter(Note == "Success", Sig != "")

cat("\nSignificant Analysis 1 results (FDR < 0.05):",
    if (nrow(sig1) > 0) "\n" else "none\n")
if (nrow(sig1) > 0) print(sig1)

cat("\nSignificant Analysis 2 results (FDR < 0.05):",
    if (nrow(sig2) > 0) "\n" else "none\n")
if (nrow(sig2) > 0) print(sig2)
