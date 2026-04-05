# ============================================================
# Part 3 | Restricted Cubic Splines — nonlinear MM biomarker associations
# Script type : Anal (analysis only — RCS fitting)
# Input       : data_processed/ukb_analysis.rds
# Output      : Part_3_Table/RCS_raw_summary.csv
#               Part_3_Table/RCS_zscore_summary.csv
#               data_processed/rcs_raw_results.rds
#               data_processed/rcs_zscore_results.rds
# Run BEFORE  : Part3_Viz_RCS_MM.R
# ============================================================


# ==================== Step 0 | Preparation ====================

## -------------------- Step 0.1 | Set Working Directory --------------------
setwd("C:/Users/l1243/Desktop/Collaborative Projects A/Claude Code MM/Part3_RCS_Analysis")

## -------------------- Step 0.2 | Path Definitions --------------------
PATH_PROCESSED <- "../data_processed"
PATH_TABLE     <- "Part_3_Table"

dir.create(PATH_TABLE,     showWarnings = FALSE, recursive = TRUE)

## -------------------- Step 0.3 | Load Packages --------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(survival)
  library(rms)
})


# ==================== Step 1 | Load Data ====================

ukb_analysis <- readRDS(file.path(PATH_PROCESSED, "ukb_analysis.rds"))

cat("Analysis dataset loaded:\n")
cat("  N =",           nrow(ukb_analysis), "\n")
cat("  Incident MM =", sum(ukb_analysis$event == 1, na.rm = TRUE), "\n\n")

dd <- datadist(ukb_analysis)
options(datadist = "dd")


# ==================== Step 2 | Define Model 3 Covariates ====================

required_base_vars      <- c("age", "sex", "ethnic", "education_college", "income", "tdi")
required_lifestyle_vars <- c("smoking", "drinking_frequency", "ipaq_activity_group", "sleep_duration_cat")
required_health_vars    <- c("BMI", "baseline_cvd", "baseline_t2d", "baseline_hypertension",
                             "family_has_cancer", "prs_tertile")
missing_indicator_vars  <- c("ipaq_activity_group_missing", "income_missing", "family_has_cancer_missing")

available_missing_indicators <- intersect(missing_indicator_vars, names(ukb_analysis))

covariates_model3 <- unique(c(
  intersect(required_base_vars,      names(ukb_analysis)),
  intersect(required_lifestyle_vars, names(ukb_analysis)),
  intersect(required_health_vars,    names(ukb_analysis)),
  available_missing_indicators
))

cat("Model 3 covariates:\n  ", paste(covariates_model3, collapse = ", "), "\n\n")


# ==================== Step 3 | Define Target Biomarkers ====================
# Category order: alphabetical, Others last
# Internal keys use underscores; display names defined separately

target_biomarkers <- list(
  "Hematology_Count" = c(
    "red_blood_cell_count",
    "haemoglobin",
    "haematocrit",
    "reticulocyte_count"
  ),
  "Hematology_Morphology" = c(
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
  "Protein_Metabolism" = c(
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


# ==================== Step 4 | Name Mapping Helpers ====================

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

category_display_names <- c(
  Hematology_Count      = "Hematology - Count",
  Hematology_Morphology = "Hematology - Morphology",
  Inflammation          = "Inflammation",
  Kidney                = "Kidney",
  Protein_Metabolism    = "Protein Metabolism",
  Others                = "Others"
)

pretty_name <- function(var) {
  if (var %in% names(biomarker_display_names)) biomarker_display_names[[var]]
  else gsub("_", " ", var)
}

pretty_cat <- function(cat) {
  if (cat %in% names(category_display_names)) category_display_names[[cat]]
  else gsub("_", " ", cat)
}


# ==================== Step 5 | Single RCS Fit Function ====================

run_single_rcs <- function(data, time_var, event_var, biomarker,
                           covariates_df, category_name,
                           knots = 3, use_zscore = FALSE) {

  message("  RCS: ", biomarker,
          " [", ifelse(use_zscore, "z-score", "raw"), "]")

  x_raw   <- data[[biomarker]]
  x_model <- if (use_zscore) as.numeric(scale(x_raw)) else x_raw

  dat <- data.frame(
    f.eid = data$f.eid,
    time  = data[[time_var]],
    event = data[[event_var]],
    x_raw = x_raw,
    x     = x_model
  ) %>%
    left_join(covariates_df, by = "f.eid") %>%
    filter(complete.cases(.))

  if (nrow(dat) < 500) {
    message("    Skipped: N = ", nrow(dat), " < 500")
    return(NULL)
  }

  dd_local <- datadist(dat)
  assign("dd", dd_local, envir = .GlobalEnv)
  options(datadist = "dd")

  cov_names <- setdiff(names(covariates_df), "f.eid")

  form <- as.formula(
    paste0("Surv(time, event) ~ rcs(x, ", knots, ") + ",
           paste(cov_names, collapse = " + "))
  )

  fit <- tryCatch(
    cph(form, data = dat, x = TRUE, y = TRUE, surv = TRUE),
    error = function(e) {
      message("    cph error: ", e$message)
      NULL
    }
  )
  if (is.null(fit)) return(NULL)

  ao          <- anova(fit)
  p_overall   <- suppressWarnings(as.numeric(ao["x",          "P"]))
  p_nonlinear <- suppressWarnings(as.numeric(ao[" Nonlinear", "P"]))

  q      <- quantile(dat$x, c(0.005, 0.995), na.rm = TRUE)
  x_grid <- seq(q[1], q[2], length.out = 200)

  pred <- as.data.frame(
    Predict(fit, x = x_grid, fun = identity, conf.int = 0.95)
  )

  ref_x   <- if (use_zscore) 0 else median(dat$x, na.rm = TRUE)
  idx_ref <- which.min(abs(pred$x - ref_x))
  eta_ref <- pred$yhat[idx_ref]

  HR       <- exp(pred$yhat  - eta_ref)
  HR_lower <- exp(pred$lower - eta_ref)
  HR_upper <- exp(pred$upper - eta_ref)

  if (use_zscore) {
    mu            <- mean(x_raw, na.rm = TRUE)
    sd0           <- sd(x_raw,   na.rm = TRUE)
    x_raw_grid    <- pred$x * sd0 + mu
  } else {
    x_raw_grid    <- pred$x
  }

  curve <- data.frame(
    biomarker   = biomarker,
    category    = category_name,
    x_raw       = x_raw_grid,
    x_model     = pred$x,
    HR          = HR,
    HR_lower    = HR_lower,
    HR_upper    = HR_upper,
    p_overall   = p_overall,
    p_nonlinear = p_nonlinear
  )

  list(
    biomarker   = biomarker,
    category    = category_name,
    curve       = curve,
    p_overall   = p_overall,
    p_nonlinear = p_nonlinear,
    use_zscore  = use_zscore,
    data_used   = dat[, c("x_raw", "x", "event")]
  )
}


# ==================== Step 6 | Run RCS for All Biomarkers ====================

run_rcs_all <- function(data, time_var, event_var,
                        target_biomarkers, covariates_df,
                        knots = 3, use_zscore = FALSE) {

  res_list <- list()
  sum_list <- list()

  for (cat in names(target_biomarkers)) {
    cat_bms <- intersect(target_biomarkers[[cat]], names(data))
    for (bm in cat_bms) {
      obj <- run_single_rcs(
        data          = data,
        time_var      = time_var,
        event_var     = event_var,
        biomarker     = bm,
        covariates_df = covariates_df,
        category_name = cat,
        knots         = knots,
        use_zscore    = use_zscore
      )
      if (!is.null(obj)) {
        res_list[[bm]] <- obj
        sum_list[[bm]] <- data.frame(
          Category    = pretty_cat(cat),
          Biomarker   = pretty_name(bm),
          RawName     = bm,
          P_overall   = obj$p_overall,
          P_nonlinear = obj$p_nonlinear,
          stringsAsFactors = FALSE
        )
      }
    }
  }

  list(results = res_list, summary = bind_rows(sum_list))
}


# ==================== Step 7 | Run Raw Version ====================

cat("===== Running RCS (raw scale) =====\n")
rcs_raw <- run_rcs_all(
  data              = ukb_analysis,
  time_var          = "followup_time",
  event_var         = "event",
  target_biomarkers = target_biomarkers,
  covariates_df     = ukb_analysis[, c("f.eid", covariates_model3)],
  knots             = 3,
  use_zscore        = FALSE
)

write.csv(rcs_raw$summary,
          file.path(PATH_TABLE, "RCS_raw_summary.csv"),
          row.names = FALSE)
saveRDS(rcs_raw, file.path(PATH_PROCESSED, "rcs_raw_results.rds"))
cat("[OK] Saved: RCS_raw_summary.csv ->", PATH_TABLE, "\n")
cat("[OK] Saved: rcs_raw_results.rds ->", PATH_PROCESSED, "\n\n")


# ==================== Step 8 | Run Z-Score Version ====================

cat("===== Running RCS (z-score scale) =====\n")
rcs_z <- run_rcs_all(
  data              = ukb_analysis,
  time_var          = "followup_time",
  event_var         = "event",
  target_biomarkers = target_biomarkers,
  covariates_df     = ukb_analysis[, c("f.eid", covariates_model3)],
  knots             = 3,
  use_zscore        = TRUE
)

write.csv(rcs_z$summary,
          file.path(PATH_TABLE, "RCS_zscore_summary.csv"),
          row.names = FALSE)
saveRDS(rcs_z, file.path(PATH_PROCESSED, "rcs_zscore_results.rds"))
cat("[OK] Saved: RCS_zscore_summary.csv ->", PATH_TABLE, "\n")
cat("[OK] Saved: rcs_zscore_results.rds ->", PATH_PROCESSED, "\n\n")


# ==================== Step 9 | Print Summary ====================

cat("===== RCS Summary (raw) =====\n")
print(rcs_raw$summary)

cat("\n===== RCS Summary (z-score) =====\n")
print(rcs_z$summary)

cat("\nDone. Biomarkers fitted (raw):", length(rcs_raw$results), "\n")
cat("Biomarkers fitted (z-score):",   length(rcs_z$results),   "\n")
