# ============================================================
# Part 2 | PheWAS-style biomarker scan for incident MM
# Script type : Anal (analysis only — Cox regression)
# Input       : data_processed/ukb_analysis.rds
#               data_processed/kept_biomarkers_baseline.rds
# Output      : Part_2_Table/*.csv
#               data_processed/phewas_results.rds
#               data_processed/phewas_m3.rds
# ============================================================


# ==================== Step 0 | Preparation ====================

## -------------------- Step 0.1 | Set Working Directory --------------------
setwd("C:/Users/l1243/Desktop/Collaborative Projects A/Claude Code MM/Part2_PheWAS_and_Cox")

## -------------------- Step 0.2 | Path Definitions --------------------
PATH_PROCESSED <- "../data_processed"   # Part 1 产出 / Part 2 分析结果
PATH_TABLE     <- "Part_2_Table"        # 结果表格

dir.create(PATH_TABLE, showWarnings = FALSE, recursive = TRUE)

## -------------------- Step 0.3 | Load Packages --------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(broom)
  library(survival)
  library(tibble)
})

## -------------------- Step 0.4 | Global Parameters --------------------
missing_threshold <- 0.20   # 与 Part 1 保持一致

system_levels <- c(
  "Kidney",
  "Hematology - Morphology",
  "Hepatobiliary",
  "Hematology - Count",
  "Protein Metabolism",
  "Lipid/Nutrition",
  "Inflammation",
  "Others"
)


# ==================== Step 1 | Load Processed Data ====================
# 直接加载 Part 1 产出的分析数据集，无需重新构建

## -------------------- Step 1.1 | Main Analysis Dataset --------------------
# ukb_analysis.rds = Part 1 中完成 biomarker CC + 协变量插补后的最终数据
ukb_phewas <- readRDS(file.path(PATH_PROCESSED, "ukb_analysis.rds"))

## -------------------- Step 1.2 | Kept Biomarker List --------------------
kept_biomarkers <- readRDS(file.path(PATH_PROCESSED, "kept_biomarkers_baseline.rds"))

cat("===== PheWAS Analysis Dataset =====\n")
cat("  N =",               nrow(ukb_phewas), "\n")
cat("  Incident MM =",     sum(ukb_phewas$event == 1, na.rm = TRUE), "\n")
cat("  Retained biomarkers =", length(kept_biomarkers), "\n\n")


# ==================== Step 2 | Biomarker Classification ====================
# 将每个 biomarker 映射到生理系统分类

classify_system <- function(biomarker) {
  dplyr::case_when(
    biomarker %in% c("cystatin_c", "creatinine", "urea", "urate") ~ "Kidney",

    biomarker %in% c(
      "platelet_crit", "platelet_distribution_width", "mean_platelet_volume",
      "red_blood_cell_width",
      "mean_corpuscular_volume", "mean_corpuscular_haemoglobin",
      "mean_corpuscular_haemoglobin_conc",
      "mean_reticulocyte_volume", "mean_sphered_cell_volume"
    ) ~ "Hematology - Morphology",

    biomarker %in% c(
      "direct_bilirubin", "total_bilirubin", "alanine_aminotransferase",
      "aspartate_aminotransferase", "alkaline_phosphatase",
      "gamma_glutamyltransferase"
    ) ~ "Hepatobiliary",

    biomarker %in% c(
      "platelet_count",
      "red_blood_cell_count", "haemoglobin", "haematocrit",
      "reticulocyte_count", "reticulocyte_percentage",
      "high_scatter_reticulocyte_count", "high_scatter_reticulocyte_percentage",
      "immature_reticulocyte_fraction"
    ) ~ "Hematology - Count",

    biomarker %in% c(
      "albumin", "total_protein", "albumin_globulin_ratio"
    ) ~ "Protein Metabolism",

    biomarker %in% c(
      "cholesterol", "ldl_direct", "hdl_cholesterol", "triglycerides",
      "apolipoprotein_a", "apolipoprotein_b", "lipoprotein_a",
      "glucose", "glycated_haemoglobin"
    ) ~ "Lipid/Nutrition",

    biomarker %in% c(
      "white_blood_cell_count", "neutrophil_count", "neutrophil_percentage",
      "lymphocyte_count", "lymphocyte_percentage", "monocyte_count",
      "monocyte_percentage", "eosinophil_count", "eosinophil_percentage",
      "basophil_count", "basophil_percentage", "c_reactive_protein",
      "nucleated_rbc_count", "nucleated_rbc_percentage"
    ) ~ "Inflammation",

    biomarker %in% c(
      "calcium", "corrected_calcium", "phosphate", "vitamin_d", "testosterone",
      "oestradiol", "shbg", "igf_1", "rheumatoid_factor"
    ) ~ "Others",

    TRUE ~ "Others"
  )
}


# ==================== Step 3 | Define Model Covariates ====================
# 三个嵌套模型：人口学 → 生活方式 → 健康状态
# 使用 intersect() 确保协变量/缺失指示变量实际存在于数据集中

## -------------------- Step 3.1 | Base Variable Sets --------------------
covariates_demo <- intersect(
  c("age", "sex", "ethnic", "education_college", "income", "tdi"),
  names(ukb_phewas)
)

lifestyle_vars <- intersect(
  c("smoking", "drinking_frequency", "ipaq_activity_group", "sleep_duration_cat"),
  names(ukb_phewas)
)

health_vars <- intersect(
  c("BMI", "baseline_cvd", "baseline_t2d", "baseline_hypertension",
    "family_has_cancer", "prs_tertile"),
  names(ukb_phewas)
)

## -------------------- Step 3.2 | Missing Indicators (if created in Part 1) --------------------
available_ind_m1 <- intersect(c("income_missing"),                    names(ukb_phewas))
available_ind_m2 <- intersect(c("income_missing",
                                 "ipaq_activity_group_missing"),       names(ukb_phewas))
available_ind_m3 <- intersect(c("income_missing",
                                 "ipaq_activity_group_missing",
                                 "family_has_cancer_missing"),         names(ukb_phewas))

## -------------------- Step 3.3 | Final Covariate Vectors --------------------
covariates_model1 <- unique(c(covariates_demo, available_ind_m1))
covariates_model2 <- unique(c(covariates_model1, lifestyle_vars, available_ind_m2))
covariates_model3 <- unique(c(covariates_model2, health_vars, available_ind_m3))

cat("Model 1 covariates:\n ", paste(covariates_model1, collapse = ", "), "\n\n")
cat("Model 2 covariates:\n ", paste(covariates_model2, collapse = ", "), "\n\n")
cat("Model 3 covariates:\n ", paste(covariates_model3, collapse = ", "), "\n\n")


# ==================== Step 4 | Cox Regression Function ====================

perform_cox_analysis_full <- function(biomarker, model_covariates, model_name, data) {

  required_vars <- unique(c("followup_time", "event", biomarker, model_covariates))
  analysis_data <- data %>%
    select(all_of(required_vars)) %>%
    filter(!is.na(followup_time), followup_time > 0, !is.na(event), !is.na(.data[[biomarker]]))

  # 样本量/事件数守门
  if (nrow(analysis_data) < 1000) {
    return(tibble(
      biomarker = biomarker, model = model_name,
      n = nrow(analysis_data),
      events = sum(analysis_data$event == 1, na.rm = TRUE),
      beta = NA_real_, se = NA_real_, HR = NA_real_,
      CI_low = NA_real_, CI_high = NA_real_, p = NA_real_,
      note = "Sample too small"
    ))
  }

  if (sum(analysis_data$event == 1, na.rm = TRUE) < 10) {
    return(tibble(
      biomarker = biomarker, model = model_name,
      n = nrow(analysis_data),
      events = sum(analysis_data$event == 1, na.rm = TRUE),
      beta = NA_real_, se = NA_real_, HR = NA_real_,
      CI_low = NA_real_, CI_high = NA_real_, p = NA_real_,
      note = "Events too few"
    ))
  }

  tryCatch({
    zname <- paste0(biomarker, "_z")
    analysis_data[[zname]] <- as.numeric(scale(analysis_data[[biomarker]]))

    if (all(is.na(analysis_data[[zname]])) || sd(analysis_data[[zname]], na.rm = TRUE) == 0) {
      return(tibble(
        biomarker = biomarker, model = model_name,
        n = nrow(analysis_data),
        events = sum(analysis_data$event == 1, na.rm = TRUE),
        beta = NA_real_, se = NA_real_, HR = NA_real_,
        CI_low = NA_real_, CI_high = NA_real_, p = NA_real_,
        note = "No variation"
      ))
    }

    formula_str <- paste0(
      "Surv(followup_time, event) ~ ", zname,
      if (length(model_covariates) > 0)
        paste0(" + ", paste(model_covariates, collapse = " + "))
      else ""
    )

    fit     <- coxph(as.formula(formula_str), data = analysis_data)
    tt      <- broom::tidy(fit)
    row_var <- tt %>% filter(term == zname)

    if (nrow(row_var) == 0) {
      return(tibble(
        biomarker = biomarker, model = model_name,
        n = nrow(analysis_data),
        events = sum(analysis_data$event == 1, na.rm = TRUE),
        beta = NA_real_, se = NA_real_, HR = NA_real_,
        CI_low = NA_real_, CI_high = NA_real_, p = NA_real_,
        note = "Coefficient not found"
      ))
    }

    beta <- row_var$estimate
    se   <- row_var$std.error

    tibble(
      biomarker = biomarker,
      model     = model_name,
      n         = nrow(analysis_data),
      events    = sum(analysis_data$event == 1, na.rm = TRUE),
      beta      = beta,
      se        = se,
      HR        = exp(beta),
      CI_low    = exp(beta - 1.96 * se),
      CI_high   = exp(beta + 1.96 * se),
      p         = row_var$p.value,
      note      = "Success"
    )

  }, error = function(e) {
    tibble(
      biomarker = biomarker, model = model_name,
      n = nrow(analysis_data),
      events = sum(analysis_data$event == 1, na.rm = TRUE),
      beta = NA_real_, se = NA_real_, HR = NA_real_,
      CI_low = NA_real_, CI_high = NA_real_, p = NA_real_,
      note = paste("Error:", substr(e$message, 1, 80))
    )
  })
}


# ==================== Step 5 | Run Cox Models (all biomarkers × 3 models) ====================

cat("===== Running Cox models =====\n")
results_list <- list()

for (bio in kept_biomarkers) {
  cat("  Running:", bio, "\n")
  results_list[[paste0(bio, "_m1")]] <- perform_cox_analysis_full(bio, covariates_model1, "Model 1", ukb_phewas)
  results_list[[paste0(bio, "_m2")]] <- perform_cox_analysis_full(bio, covariates_model2, "Model 2", ukb_phewas)
  results_list[[paste0(bio, "_m3")]] <- perform_cox_analysis_full(bio, covariates_model3, "Model 3", ukb_phewas)
}

cat("\n")

## -------------------- Step 5.1 | Compile & Annotate Results --------------------
phewas_results <- bind_rows(results_list) %>%
  mutate(
    system = classify_system(biomarker),
    system = factor(system, levels = system_levels)
  ) %>%
  group_by(model) %>%
  mutate(
    p_fdr  = ifelse(note == "Success" & !is.na(p), p.adjust(p, method = "BH"),          NA_real_),
    p_bonf = ifelse(note == "Success" & !is.na(p), p.adjust(p, method = "bonferroni"),   NA_real_)
  ) %>%
  ungroup() %>%
  mutate(
    p_fdr_safe  = ifelse(is.na(p_fdr), NA_real_, pmax(p_fdr, 1e-300)),
    logfdr      = -log10(p_fdr_safe),
    sig_fdr     = !is.na(p_fdr) & p_fdr < 0.05,
    sig_nominal = !is.na(p)     & p     < 0.05,
    direction   = case_when(
      is.na(beta) ~ NA_character_,
      beta > 0    ~ "Higher biomarker -> higher MM risk",
      beta < 0    ~ "Higher biomarker -> lower MM risk",
      TRUE        ~ "Neutral"
    ),
    HR_CI = ifelse(
      is.na(HR),
      NA_character_,
      paste0(sprintf("%.3f", HR), " (",
             sprintf("%.3f", CI_low), "-",
             sprintf("%.3f", CI_high), ")")
    )
  )


# ==================== Step 6 | Save Results ====================

## -------------------- Step 6.1 | Full Results (all models) --------------------
write.csv(
  phewas_results,
  file.path(PATH_TABLE, "MM_biomarker_phewas_all_models.csv"),
  row.names = FALSE
)
saveRDS(phewas_results, file.path(PATH_PROCESSED, "phewas_results.rds"))
cat("[OK] Saved: MM_biomarker_phewas_all_models.csv ->", PATH_TABLE, "\n")

## -------------------- Step 6.2 | Model 3 Main Results --------------------
phewas_m3 <- phewas_results %>%
  filter(model == "Model 3") %>%
  arrange(p_fdr, p)

write.csv(phewas_m3, file.path(PATH_TABLE, "MM_biomarker_phewas_model3.csv"), row.names = FALSE)
saveRDS(phewas_m3, file.path(PATH_PROCESSED, "phewas_m3.rds"))
cat("[OK] Saved: MM_biomarker_phewas_model3.csv ->", PATH_TABLE, "\n")

## -------------------- Step 6.3 | Significant Results (FDR < 0.05) --------------------
phewas_m3_sig <- phewas_m3 %>% filter(note == "Success", !is.na(p_fdr), p_fdr < 0.05)

write.csv(phewas_m3_sig, file.path(PATH_TABLE, "MM_biomarker_phewas_model3_sig.csv"), row.names = FALSE)
cat("[OK] Saved: MM_biomarker_phewas_model3_sig.csv ->", PATH_TABLE, "\n")

## -------------------- Step 6.4 | Removed / Kept Biomarker Lists --------------------
# 直接从 Part 1 的 kept_biomarkers 推断（与 Part 1 保持一致，不重复筛除）
cat("[INFO] Biomarker lists already exported by Part 1 (baseline_*_missing*.csv)\n\n")


# ==================== Step 7 | Print Summary ====================

cat("====================\n")
cat("PheWAS Cox analysis complete.\n")
cat("  Final N         :", nrow(ukb_phewas), "\n")
cat("  Incident MM     :", sum(ukb_phewas$event == 1, na.rm = TRUE), "\n")
cat("  Biomarkers tested:", length(kept_biomarkers), "\n")
cat("  Model 3 FDR-sig  :", sum(phewas_m3$sig_fdr, na.rm = TRUE), "\n")
cat("====================\n\n")

pretty_biomarker_name <- function(x) {
  x <- stringr::str_replace_all(x, "_", " ")
  x <- stringr::str_to_title(x)
  x <- stringr::str_replace_all(x, "\\bC Reactive Protein\\b",  "C-Reactive Protein")
  x <- stringr::str_replace_all(x, "\\bHdl Cholesterol\\b",     "HDL Cholesterol")
  x <- stringr::str_replace_all(x, "\\bLdl Direct\\b",          "Direct LDL Cholesterol")
  x <- stringr::str_replace_all(x, "\\bIgf 1\\b",               "IGF-1")
  x <- stringr::str_replace_all(x, "\\bShbg\\b",                "SHBG")
  x <- stringr::str_replace_all(x, "\\bAlbumin Globulin Ratio\\b", "Albumin/Globulin Ratio")
  x
}

if (nrow(phewas_m3_sig) > 0) {
  cat("Significant results (Model 3, FDR < 0.05):\n")
  print(
    phewas_m3_sig %>%
      mutate(biomarker_full = pretty_biomarker_name(biomarker)) %>%
      select(system, biomarker_full, n, events, HR_CI, p, p_fdr) %>%
      arrange(p_fdr, p)
  )
} else {
  cat("No biomarkers reach FDR < 0.05 in Model 3.\n")
}
