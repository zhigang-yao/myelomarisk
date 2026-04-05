# ============================================================
# Part 6 | Prediction Model Evaluation — analysis
# Script type : Anal (analysis only)
# Input       : data_processed/ukb_analysis.rds
# Output      : Part_6_Table/Comprehensive_Performance_Table.csv
#               Part_6_Table/KM_Quantitative_Statistics.csv
#               data_processed/prediction_analysis_results.rds
# Run BEFORE  : Part6_Viz_Prediction_MM.R
# ============================================================


# ==================== Step 0 | Preparation ====================

## -------------------- Step 0.1 | Set Working Directory --------------------
setwd("/Users/eurus2003/Downloads/Claude Code MM/Part6_Prediction")

## -------------------- Step 0.2 | Path Definitions --------------------
PATH_PROCESSED <- "../data_processed"
PATH_TABLE     <- "Part_6_Table"

dir.create(PATH_TABLE, showWarnings = FALSE, recursive = TRUE)

## -------------------- Step 0.3 | Load Packages --------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(survival)
  library(timeROC)
})

cat("Starting Multiple Myeloma prediction model evaluation...\n")


# ==================== Step 1 | Load Data ====================

ukb_analysis <- readRDS(file.path(PATH_PROCESSED, "ukb_analysis.rds"))

cat("Analysis dataset loaded:\n")
cat("  N =",           nrow(ukb_analysis), "\n")
cat("  Incident MM =", sum(ukb_analysis$event == 1, na.rm = TRUE), "\n\n")


# ==================== Step 2 | Define Model Variables ====================

model1_vars <- c("age", "sex", "ethnic", "education_college", "income", "tdi")
model2_vars <- c(model1_vars,
                 "smoking", "drinking_frequency", "ipaq_activity_group",
                 "sleep_duration_cat", "baseline_cvd", "baseline_t2d",
                 "baseline_hypertension", "family_has_cancer", "BMI")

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

biomarkers  <- unlist(target_biomarkers)
model3_vars <- c(model2_vars, biomarkers)


# ==================== Step 3 | Check Variable Availability ====================

model1_available <- intersect(model1_vars, names(ukb_analysis))
model2_available <- intersect(model2_vars, names(ukb_analysis))
model3_available <- intersect(model3_vars, names(ukb_analysis))

cat("Model variable availability:\n")
cat("  Model 1:", length(model1_available), "/", length(model1_vars), "variables\n")
cat("  Model 2:", length(model2_available), "/", length(model2_vars), "variables\n")
cat("  Model 3:", length(model3_available), "/", length(model3_vars), "variables\n\n")


# ==================== Step 4 | Prepare Analysis Dataset ====================

analysis_vars <- unique(c("f.eid", "followup_time", "event", model3_available))
analysis_data <- ukb_analysis %>%
  select(all_of(analysis_vars)) %>%
  filter(!is.na(followup_time), !is.na(event), followup_time > 0) %>%
  filter(if_all(all_of(c("age", "sex")), ~ !is.na(.))) %>%
  filter(if_all(all_of(intersect(biomarkers, names(.))), ~ !is.na(.)))

cat("Final analysis sample:\n")
cat("  N =",        nrow(analysis_data), "\n")
cat("  MM cases =", sum(analysis_data$event), "\n\n")


# ==================== Step 5 | Cross-Validation Analysis Function ====================

perform_analysis <- function(data, cutoff_years, model_available_list, n_iterations = 10) {
  cat(paste0("\n=== Starting ", cutoff_years,
             "-year analysis (", n_iterations, " iterations) ===\n"))

  model_formulas <- list(
    "Model 1: Sociodemographic"       = paste(
      "Surv(followup_time, event) ~",
      paste(intersect(model_available_list[[1]], names(data)), collapse = " + ")),
    "Model 2: + Lifestyle & Clinical" = paste(
      "Surv(followup_time, event) ~",
      paste(intersect(model_available_list[[2]], names(data)), collapse = " + ")),
    "Model 3: + Biomarkers"           = paste(
      "Surv(followup_time, event) ~",
      paste(intersect(model_available_list[[3]], names(data)), collapse = " + "))
  )

  results_summary     <- data.frame()
  performance_metrics <- data.frame()
  roc_store    <- list(cutoff_years = cutoff_years,
                       model1 = list(), model2 = list(), model3 = list())
  km_data_list <- list()
  total_tasks  <- n_iterations * length(model_formulas)
  current_task <- 0

  for (iter in 1:n_iterations) {
    set.seed(123 + iter)
    train_indices <- sample(1:nrow(data), size = floor(0.7 * nrow(data)))
    train_data    <- data[ train_indices, ]
    test_data     <- data[-train_indices, ]

    for (i in seq_along(model_formulas)) {
      model_name   <- names(model_formulas)[i]
      current_task <- current_task + 1
      progress     <- round(current_task / total_tasks * 100)
      bar <- paste0(
        paste(rep("\u2588", round(40 * progress / 100)), collapse = ""),
        paste(rep("\u2591", 40 - round(40 * progress / 100)), collapse = "")
      )
      cat(sprintf("\rProgress: [%s] %d%% - Iter %d/%d, Model: %s",
                  bar, progress, iter, n_iterations, substr(model_name, 1, 15)))

      tryCatch({
        fit     <- coxph(as.formula(model_formulas[[i]]), data = train_data)
        test_lp <- predict(fit, newdata = test_data, type = "lp")

        # Time-truncated C-index
        test_temp <- test_data %>%
          mutate(
            t_cut = pmin(followup_time, cutoff_years),
            e_cut = ifelse(followup_time <= cutoff_years, event, 0)
          )
        c_val <- 1 - survival::concordance(
          Surv(t_cut, e_cut) ~ test_lp, data = test_temp
        )$concordance

        # timeROC AUC
        res_roc <- timeROC(
          T         = test_data$followup_time,
          delta     = test_data$event,
          marker    = test_lp,
          cause     = 1,
          weighting = "marginal",
          times     = cutoff_years,
          iid       = FALSE
        )

        # Sensitivity / Specificity at Youden index
        idx      <- which.max(res_roc$TP[, 2] - res_roc$FP[, 2])
        sens_val <- res_roc$TP[idx, 2]
        spec_val <- 1 - res_roc$FP[idx, 2]

        results_summary <- rbind(results_summary, data.frame(
          iteration    = iter,
          model        = model_name,
          cutoff_years = cutoff_years,
          test_c_index = c_val
        ))
        performance_metrics <- rbind(performance_metrics, data.frame(
          iteration    = iter,
          model        = model_name,
          cutoff_years = cutoff_years,
          auc          = res_roc$AUC[2],
          sensitivity  = sens_val,
          specificity  = spec_val
        ))

        if (i == 1) roc_store$model1[[length(roc_store$model1) + 1]] <- res_roc
        if (i == 2) roc_store$model2[[length(roc_store$model2) + 1]] <- res_roc
        if (i == 3) roc_store$model3[[length(roc_store$model3) + 1]] <- res_roc

        if (iter == 1) {
          test_temp$risk_group <- cut(
            test_lp,
            breaks = quantile(test_lp, c(0, 0.1, 0.9, 1), na.rm = TRUE),
            labels = c("Low", "Intermediate", "High"),
            include.lowest = TRUE
          )
          km_data_list[[paste(model_name, cutoff_years, "year")]] <-
            test_temp %>%
            rename(followup_time_cut = t_cut, event_cut = e_cut) %>%
            select(followup_time_cut, event_cut, risk_group)
        }
      }, error = function(e) {})
    }
  }
  cat("\n")

  list(
    results_summary     = results_summary,
    performance_metrics = performance_metrics,
    roc_store           = roc_store,
    km_data_list        = km_data_list
  )
}


# ==================== Step 6 | Run Analysis ====================

model_available_list <- list(model1_available, model2_available, model3_available)

analysis_5yr  <- perform_analysis(analysis_data, 5,  model_available_list, n_iterations = 10)
analysis_10yr <- perform_analysis(analysis_data, 10, model_available_list, n_iterations = 10)

combined_results     <- rbind(analysis_5yr$results_summary,     analysis_10yr$results_summary)
combined_performance <- rbind(analysis_5yr$performance_metrics, analysis_10yr$performance_metrics)
combined_km_data     <- c(analysis_5yr$km_data_list,            analysis_10yr$km_data_list)


# ==================== Step 7 | Generate Performance Table ====================

cat("=== Generating performance summary table ===\n")

final_table <- combined_performance %>%
  group_by(model, cutoff_years) %>%
  summarise(
    auc_avg  = mean(auc,         na.rm = TRUE),
    auc_sd   = sd(auc,           na.rm = TRUE),
    sens_avg = mean(sensitivity, na.rm = TRUE),
    sens_sd  = sd(sensitivity,   na.rm = TRUE),
    spec_avg = mean(specificity, na.rm = TRUE),
    spec_sd  = sd(specificity,   na.rm = TRUE),
    .groups  = "drop"
  ) %>%
  left_join(
    combined_results %>%
      group_by(model, cutoff_years) %>%
      summarise(
        c_avg = mean(test_c_index, na.rm = TRUE),
        c_se  = sd(test_c_index,   na.rm = TRUE) / sqrt(n()),
        .groups = "drop"
      ),
    by = c("model", "cutoff_years")
  ) %>%
  mutate(
    `C-index (95% CI)` = paste0(
      round(c_avg, 4), " (",
      round(c_avg - 1.96 * c_se, 4), "-",
      round(c_avg + 1.96 * c_se, 4), ")"
    ),
    `AUC (timeROC)` = paste0(round(auc_avg, 4), " \u00b1 ", round(auc_sd, 4)),
    Sensitivity     = paste0(round(sens_avg, 3), " \u00b1 ", round(sens_sd, 3)),
    Specificity     = paste0(round(spec_avg, 3), " \u00b1 ", round(spec_sd, 3)),
    Period          = paste0(cutoff_years, "-year")
  ) %>%
  select(model, Period, `C-index (95% CI)`, `AUC (timeROC)`, Sensitivity, Specificity)

print(final_table)
write.csv(final_table,
          file.path(PATH_TABLE, "Comprehensive_Performance_Table.csv"),
          row.names = FALSE)
cat("[OK] Saved: Comprehensive_Performance_Table.csv ->", PATH_TABLE, "\n")


# ==================== Step 8 | Extract KM Quantitative Statistics ====================

cat("=== Extracting KM quantitative statistics ===\n")

extract_km_stats <- function(km_data_list) {
  km_stats_all <- data.frame()

  for (name in names(km_data_list)) {
    data <- km_data_list[[name]]
    if (is.null(data)) next

    model_label  <- gsub(" [0-9]+ year", "", name)
    period_label <- gsub(".* ([0-9]+) year", "\\1", name)

    logrank <- survdiff(Surv(followup_time_cut, event_cut) ~ risk_group, data = data)
    p_val   <- 1 - pchisq(logrank$chisq, length(logrank$n) - 1)

    fit      <- survfit(Surv(followup_time_cut, event_cut) ~ risk_group, data = data)
    fit_summ <- summary(fit, times = as.numeric(period_label))

    group_stats <- data.frame(
      Model                        = model_label,
      Target_Period                = paste0(period_label, "-year"),
      Risk_Group                   = gsub("risk_group=", "", fit_summ$strata),
      N_at_risk                    = fit_summ$n.risk,
      N_events_total               = fit_summ$n.event,
      Cumulative_Incidence_Percent = round((1 - fit_summ$surv)  * 100, 3),
      Lower_95_CI_Percent          = round((1 - fit_summ$upper) * 100, 3),
      Upper_95_CI_Percent          = round((1 - fit_summ$lower) * 100, 3),
      LogRank_P_Value              = ifelse(p_val < 0.001, "<0.001", round(p_val, 4)),
      stringsAsFactors = FALSE
    )
    km_stats_all <- rbind(km_stats_all, group_stats)
  }
  km_stats_all
}

km_quantitative_results <- extract_km_stats(combined_km_data)
km_quantitative_results$Model <- gsub("Model 2:.*", "Clinical Model",
                                      km_quantitative_results$Model)
km_quantitative_results$Model <- gsub("Model 3:.*", "Clinical + Biomarker Model",
                                      km_quantitative_results$Model)

print(km_quantitative_results)
write.csv(km_quantitative_results,
          file.path(PATH_TABLE, "KM_Quantitative_Statistics.csv"),
          row.names = FALSE)
cat("[OK] Saved: KM_Quantitative_Statistics.csv ->", PATH_TABLE, "\n")


# ==================== Step 9 | Save Intermediate Results ====================

saveRDS(
  list(
    analysis_5yr     = analysis_5yr,
    analysis_10yr    = analysis_10yr,
    combined_km_data = combined_km_data
  ),
  file.path(PATH_PROCESSED, "prediction_analysis_results.rds")
)
cat("[OK] Saved: prediction_analysis_results.rds ->", PATH_PROCESSED, "\n")

cat("\n===== Part6_Anal_Prediction_MM done =====\n")
cat("Tables saved to:", PATH_TABLE, "\n")
