# ==================== Step 0 | Preparation ====================
# 作用：设置工作目录、定义统一路径变量、加载依赖包、初始化 QC 日志

## -------------------- Step 0.1 | Set Working Directory --------------------
setwd("C:/Users/l1243/Desktop/Collaborative Projects A/Claude Code MM/Part1_Overview_and_Baselin_Char")

## -------------------- Step 0.2 | Path Definitions --------------------
# 路径定义（相对于工作目录）
PATH_RAW       <- "../Data_Raw"       # 原始数据
PATH_PROCESSED <- "../data_processed" # 中间分析数据（供后续脚本使用）
PATH_TABLE     <- "Part_1_Table"      # Table 输出
PATH_FIGURE    <- "Part_1_Figure"     # Figure 输出（本脚本暂无图片输出，路径已预留）

## -------------------- Step 0.3 | Create Output Directories --------------------
dir.create(PATH_PROCESSED, showWarnings = FALSE, recursive = TRUE)
dir.create(PATH_TABLE,     showWarnings = FALSE, recursive = TRUE)
dir.create(PATH_FIGURE,    showWarnings = FALSE, recursive = TRUE)

## -------------------- Step 0.4 | Load Packages --------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(tibble)
  library(purrr)
  library(readr)
  library(tableone)
})

## -------------------- Step 0.5 | Initialize QC Log --------------------
qc_log_path <- "Part1_QC_Summary.txt"
qc_con      <- file(qc_log_path, open = "wt")
sink(qc_con, split = TRUE)

cat("===== Part1 Baseline Processing (PheWAS-aligned QC) =====\n")
cat("Start time:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")


# ==================== Step 1 | Load Data ====================
# 作用：载入 MM PheWAS 分析所需的各类原始数据源

## -------------------- Step 1.1 | Sociodemographic --------------------
ukb_socdem <- readRDS(file.path(PATH_RAW, "ukb_socdem.rds"))

## -------------------- Step 1.2 | Lifestyle --------------------
ukb_smoking  <- readRDS(file.path(PATH_RAW, "ukb_smoking.rds"))
ukb_activity <- readRDS(file.path(PATH_RAW, "ukb_activity.rds"))
ukb_sleep    <- readRDS(file.path(PATH_RAW, "ukb_sleep.rds"))
ukb_drinking <- readRDS(file.path(PATH_RAW, "ukb_drinking_frequency_baseline.rds"))

## -------------------- Step 1.3 | Follow-up & Death --------------------
ukb_death   <- readRDS(file.path(PATH_RAW, "ukb_death.rds"))
ukb_ongoing <- readRDS(file.path(PATH_RAW, "ukb_ongoing.rds"))

## -------------------- Step 1.4 | Disease Outcomes --------------------
ukb_disease_MM    <- readRDS(file.path(PATH_RAW, "ukb_disease_MM.rds"))
ukb_cancer_date   <- readRDS(file.path(PATH_RAW, "ukb_cancer_date.rds"))
ukb_disease_covar <- readRDS(file.path(PATH_RAW, "ukb_disease_covar.rds"))

## -------------------- Step 1.5 | Baseline Measurements --------------------
ukb_baseline_measurement <- readRDS(file.path(PATH_RAW, "ukb_baseline_measurement.rds"))
ukb_blood                <- readRDS(file.path(PATH_RAW, "ukb_blood_raw.rds"))

## -------------------- Step 1.6 | PRS & Family History --------------------
ukb_mm_prs       <- readRDS(file.path(PATH_RAW, "ukb_mm_prs.rds"))
ukb_family_history <- readRDS(file.path(PATH_RAW, "ukb_family_history.rds"))

cat("Loaded tables.\n\n")


# ==================== Step 2 | Derive Biomarkers ====================
# 作用：在筛选前生成派生生物标志物，与 PheWAS 口径对齐

ukb_blood <- ukb_blood %>%
  mutate(
    albumin_globulin_ratio = ifelse(
      !is.na(albumin) & !is.na(total_protein) & (total_protein - albumin) > 0,
      albumin / (total_protein - albumin),
      NA_real_
    ),
    corrected_calcium = ifelse(
      !is.na(calcium) & !is.na(albumin),
      calcium + 0.02 * (40 - albumin),
      NA_real_
    )
  )

cat("Derived biomarkers created: albumin_globulin_ratio, corrected_calcium\n\n")


# ==================== Step 3 | Define Target Biomarkers ====================
# 作用：定义目标分析生物标志物列表及缺失率阈值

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
  "Kidney" = c("cystatin_c"),
  "Others" = c("corrected_calcium")
)

analysis_keys <- unique(unlist(target_biomarkers))
cat("Analysis biomarker keys (requested):\n", paste(analysis_keys, collapse = ", "), "\n\n")

# biomarker 缺失率阈值（与 PheWAS 一致）
missing_threshold <- 0.20
cat("Biomarker missingness threshold:", missing_threshold * 100, "%\n\n")

# 定义"PheWAS 同款候选 biomarker 集合"
# 目的：让基线 ukb_analysis 的 complete-case 口径与 ukb_phewas 完全一致（预期保留 59 个）
blood_biomarker_cols_raw <- names(ukb_blood)[2:62]
derived_biomarkers       <- c("albumin_globulin_ratio", "corrected_calcium")
blood_biomarker_cols_all <- unique(c(
  blood_biomarker_cols_raw,
  intersect(derived_biomarkers, names(ukb_blood))
))

cat("PheWAS-style candidate biomarkers for baseline CC: ", length(blood_biomarker_cols_all), "\n", sep = "")

# 从血液表选择（保留原始 albumin/calcium 便于回溯）
bio_sel <- ukb_blood %>%
  select(f.eid, any_of(unique(c(blood_biomarker_cols_all, "albumin", "calcium"))))

prs_sel <- ukb_mm_prs %>%
  select(f.eid, prs_sum_std, prs_tertile)


# ==================== Step 4 | Build Analysis Base Table ====================
# 作用：左连接各数据块，构建基线主分析基表（不做 biomarker complete-case）

ukb_analysis_base <- ukb_socdem %>%
  select(f.eid, baseline_date, age, sex, ethnic, income, education_college, tdi) %>%
  left_join(ukb_smoking   %>% select(f.eid, smoking),              by = "f.eid") %>%
  left_join(ukb_drinking  %>% select(f.eid, drinking_frequency),   by = "f.eid") %>%
  left_join(ukb_baseline_measurement %>% select(f.eid, BMI),       by = "f.eid") %>%
  left_join(ukb_activity  %>% select(f.eid, ipaq_activity_group),  by = "f.eid") %>%
  left_join(ukb_sleep     %>% select(f.eid, sleep_duration_cat),   by = "f.eid") %>%
  left_join(ukb_ongoing   %>% select(f.eid, dropout_date),         by = "f.eid") %>%
  left_join(ukb_death     %>% select(f.eid, death_date),           by = "f.eid") %>%
  left_join(ukb_disease_MM    %>% select(f.eid, diagnosis_date),   by = "f.eid") %>%
  left_join(ukb_cancer_date   %>% select(f.eid, first_cancer_date),by = "f.eid") %>%
  left_join(ukb_disease_covar,                                      by = "f.eid") %>%
  left_join(ukb_family_history %>% select(f.eid, family_has_cancer), by = "f.eid") %>%
  left_join(bio_sel,                                                by = "f.eid") %>%
  left_join(prs_sel,                                                by = "f.eid") %>%
  mutate(
    baseline_date    = as.Date(baseline_date),
    diagnosis_date   = as.Date(diagnosis_date),
    death_date       = as.Date(death_date),
    dropout_date     = as.Date(dropout_date),
    first_cancer_date = as.Date(first_cancer_date),

    followup_end = pmin(death_date, dropout_date, as.Date("2024-01-01"), na.rm = TRUE),

    event = ifelse(
      !is.na(diagnosis_date) &
        diagnosis_date > baseline_date &
        diagnosis_date <= followup_end,
      1L, 0L
    ),

    followup_time = ifelse(
      !is.na(diagnosis_date) & diagnosis_date > baseline_date,
      as.numeric(difftime(diagnosis_date, baseline_date, units = "days")) / 365.25,
      as.numeric(difftime(followup_end, baseline_date, units = "days")) / 365.25
    ),
    followup_time = pmax(followup_time, 0),

    diagnosis_date_history = ifelse(
      !is.na(diagnosis_date) & diagnosis_date <= baseline_date,
      "Yes", "No"
    ),

    cancer_before_baseline = !is.na(first_cancer_date) & first_cancer_date <= baseline_date,

    # CVD
    cvd_date = {
      cvd_dates <- list(I20, I21, I22, I23, I24, I25, I50, I60, I61, I62, I63, I64)
      cvd_dates_valid <- cvd_dates[sapply(cvd_dates, function(x) !all(is.na(x)))]
      if (length(cvd_dates_valid) > 0) {
        do.call(pmin, c(cvd_dates_valid, list(na.rm = TRUE)))
      } else {
        rep(as.Date(NA), length(baseline_date))
      }
    },
    baseline_cvd = case_when(
      is.na(baseline_date)                             ~ NA_character_,
      !is.na(cvd_date) & cvd_date < baseline_date      ~ "Yes",
      TRUE                                             ~ "No"
    ),

    # T2D
    t2d_date = {
      if (!all(is.na(E11))) pmin(E11, na.rm = TRUE) else rep(as.Date(NA), length(baseline_date))
    },
    baseline_t2d = case_when(
      is.na(baseline_date)                             ~ NA_character_,
      !is.na(t2d_date) & t2d_date < baseline_date      ~ "Yes",
      TRUE                                             ~ "No"
    ),

    # HTN
    hypertension_date = {
      htn_dates <- list(I10, I11, I12, I13, I15)
      htn_dates_valid <- htn_dates[sapply(htn_dates, function(x) !all(is.na(x)))]
      if (length(htn_dates_valid) > 0) {
        do.call(pmin, c(htn_dates_valid, list(na.rm = TRUE)))
      } else {
        rep(as.Date(NA), length(baseline_date))
      }
    },
    baseline_hypertension = case_when(
      is.na(baseline_date)                                               ~ NA_character_,
      !is.na(hypertension_date) & hypertension_date < baseline_date      ~ "Yes",
      TRUE                                                               ~ "No"
    ),

    smoking            = factor(smoking),
    drinking_frequency = factor(drinking_frequency),
    sleep_duration_cat = factor(sleep_duration_cat),
    family_has_cancer  = factor(family_has_cancer, levels = c("No", "Yes")),
    baseline_cvd       = factor(baseline_cvd,       levels = c("No", "Yes")),
    baseline_t2d       = factor(baseline_t2d,       levels = c("No", "Yes")),
    baseline_hypertension = factor(baseline_hypertension, levels = c("No", "Yes")),

    ipaq_activity_group = dplyr::recode(
      ipaq_activity_group,
      `0` = "Low",
      `1` = "Middle",
      `2` = "High",
      .default = NA_character_
    ),
    ipaq_activity_group = factor(ipaq_activity_group, levels = c("Low", "Middle", "High"))
  )

cat("After merging base tables, N =", nrow(ukb_analysis_base), "\n")
cat("Raw events (before exclusions), event=1:", sum(ukb_analysis_base$event == 1, na.rm = TRUE), "\n\n")


# ==================== Step 5 | Apply Exclusion Criteria ====================
# 作用：排除基线前 MM、基线前癌症、无效随访记录

ukb_analysis_base <- ukb_analysis_base %>%
  filter(diagnosis_date_history == "No") %>%
  filter(!cancer_before_baseline) %>%
  filter(!is.na(followup_time), followup_time > 0, !is.na(event))

cat("After excluding prevalent MM / baseline cancer / invalid follow-up:\n")
cat("  N =",      nrow(ukb_analysis_base), "\n")
cat("  events =", sum(ukb_analysis_base$event == 1, na.rm = TRUE), "\n\n")


# ==================== Step 6 | Biomarker Missingness Filtering ====================
# 作用：按 blood_biomarker_cols_all 扫描缺失率，保留 <= 20% 缺失的 biomarker

keys_for_missing_scan <- intersect(blood_biomarker_cols_all, names(ukb_analysis_base))

biomarker_missing_df <- tibble(
  biomarker    = keys_for_missing_scan,
  missing_prop = map_dbl(keys_for_missing_scan, ~ mean(is.na(ukb_analysis_base[[.x]])))
) %>% arrange(desc(missing_prop))

write.csv(
  biomarker_missing_df,
  file.path(PATH_TABLE, "baseline_biomarker_missing_rate.csv"),
  row.names = FALSE
)

kept_biomarkers    <- biomarker_missing_df %>% filter(missing_prop <= missing_threshold) %>% pull(biomarker)
removed_biomarkers <- setdiff(keys_for_missing_scan, kept_biomarkers)

cat("Biomarker missingness filtering:\n")
cat("  Removed (missing >", missing_threshold * 100, "%):", length(removed_biomarkers), "\n")
cat("  Kept:", length(kept_biomarkers), "\n\n")

if (length(kept_biomarkers) != 59) {
  cat("WARNING: kept_biomarkers != 59 (current =", length(kept_biomarkers), ")\n")
  cat("   请检查 ukb_blood 的 2:62 是否确实为原始 61 个 biomarker 列，或 missing_threshold 是否应调整。\n\n")
}

write.csv(
  biomarker_missing_df %>%
    filter(missing_prop > missing_threshold) %>%
    mutate(
      missing_pct = round(missing_prop * 100, 2),
      reason      = paste0("Removed: missing > ", missing_threshold * 100, "%")
    ),
  file.path(PATH_TABLE, "baseline_removed_biomarkers_gt20pct_missing.csv"),
  row.names = FALSE
)

write.csv(
  biomarker_missing_df %>%
    filter(missing_prop <= missing_threshold) %>%
    mutate(missing_pct = round(missing_prop * 100, 2)),
  file.path(PATH_TABLE, "baseline_kept_biomarkers_le20pct_missing.csv"),
  row.names = FALSE
)

saveRDS(kept_biomarkers, file.path(PATH_PROCESSED, "kept_biomarkers_baseline.rds"))
cat("[OK] Saved: kept_biomarkers_baseline.rds ->", PATH_PROCESSED, "\n\n")


# ==================== Step 7 | Biomarker Complete-Case Dataset ====================
# 作用：仅对保留 biomarker 做 complete-case，生成 ukb_analysis_bio_cc

ukb_analysis_bio_cc <- ukb_analysis_base %>%
  filter(if_all(all_of(kept_biomarkers), ~ !is.na(.)))

cat("After biomarker complete-case on kept biomarkers:\n")
cat("  N =",      nrow(ukb_analysis_bio_cc), "\n")
cat("  events =", sum(ukb_analysis_bio_cc$event == 1, na.rm = TRUE), "\n\n")

saveRDS(ukb_analysis_bio_cc, file.path(PATH_PROCESSED, "ukb_analysis_biomarker_cc.rds"))
cat("[OK] Saved: ukb_analysis_biomarker_cc.rds ->", PATH_PROCESSED, "\n\n")


# ==================== Step 8 | Covariate Missing Data Handling ====================
# 作用：
#   1) 报告各协变量缺失率（基于 biomarker CC 样本）
#   2) <= 5% 缺失 -> 连续变量中位数填补，分类变量众数填补
#   >  5% 缺失 -> 同上填补 + 额外创建缺失指示变量

ukb_analysis <- ukb_analysis_bio_cc

vars_categorical <- intersect(
  c("sex", "ethnic", "education_college", "income",
    "smoking", "sleep_duration_cat", "ipaq_activity_group", "drinking_frequency",
    "baseline_cvd", "baseline_t2d", "baseline_hypertension",
    "family_has_cancer", "prs_tertile"),
  names(ukb_analysis)
)

vars_continuous <- intersect(
  c("age", "BMI", "tdi", "prs_sum_std"),
  names(ukb_analysis)
)

miss_rate <- sapply(
  ukb_analysis[, c(vars_categorical, vars_continuous), drop = FALSE],
  function(x) mean(is.na(x))
)

miss_rate_df <- data.frame(var = names(miss_rate), rate = as.numeric(miss_rate)) %>%
  arrange(desc(rate))

write.csv(
  miss_rate_df,
  file.path(PATH_TABLE, "baseline_covariate_missing_rate.csv"),
  row.names = FALSE
)
cat("Covariate missingness (post biomarker-CC) written to:", file.path(PATH_TABLE, "baseline_covariate_missing_rate.csv"), "\n\n")

vars_cat_low_missing  <- miss_rate_df$var[miss_rate_df$var %in% vars_categorical & miss_rate_df$rate <= 0.05]
vars_cat_high_missing <- miss_rate_df$var[miss_rate_df$var %in% vars_categorical & miss_rate_df$rate >  0.05]
vars_con_low_missing  <- miss_rate_df$var[miss_rate_df$var %in% vars_continuous  & miss_rate_df$rate <= 0.05]
vars_con_high_missing <- miss_rate_df$var[miss_rate_df$var %in% vars_continuous  & miss_rate_df$rate >  0.05]

# 连续变量：低缺失率 -> 中位数填补
if (length(vars_con_low_missing) > 0) {
  ukb_analysis <- ukb_analysis %>%
    mutate(across(all_of(vars_con_low_missing),
                  ~ ifelse(is.na(.x), median(.x, na.rm = TRUE), .x)))
}

# 分类变量：低缺失率 -> 众数填补
if (length(vars_cat_low_missing) > 0) {
  ukb_analysis <- ukb_analysis %>%
    mutate(across(all_of(vars_cat_low_missing), ~ {
      x        <- as.character(.x)
      ux       <- x[!is.na(x)]
      mode_val <- if (length(ux) > 0) names(sort(table(ux), decreasing = TRUE))[1] else NA_character_
      factor(ifelse(is.na(x), mode_val, x), levels = levels(.x))
    }))
}

# 连续变量：高缺失率 -> 中位数填补 + 缺失指示变量
if (length(vars_con_high_missing) > 0) {
  for (var in vars_con_high_missing) {
    indicator_var <- paste0(var, "_missing")
    ukb_analysis[[indicator_var]] <- factor(
      ifelse(is.na(ukb_analysis[[var]]), "Missing", "Not Missing"),
      levels = c("Not Missing", "Missing")
    )
    medv <- median(ukb_analysis[[var]], na.rm = TRUE)
    ukb_analysis[[var]] <- ifelse(is.na(ukb_analysis[[var]]), medv, ukb_analysis[[var]])
  }
}

# 分类变量：高缺失率 -> 众数填补 + 缺失指示变量
if (length(vars_cat_high_missing) > 0) {
  for (var in vars_cat_high_missing) {
    indicator_var <- paste0(var, "_missing")
    ukb_analysis[[indicator_var]] <- factor(
      ifelse(is.na(ukb_analysis[[var]]), "Missing", "Not Missing"),
      levels = c("Not Missing", "Missing")
    )
    x        <- as.character(ukb_analysis[[var]])
    ux       <- x[!is.na(x)]
    mode_val <- if (length(ux) > 0) names(sort(table(ux), decreasing = TRUE))[1] else "Unknown"
    ukb_analysis[[var]] <- factor(ifelse(is.na(x), mode_val, x), levels = levels(ukb_analysis[[var]]))
  }
}

# PRS 专项处理
if ("prs_sum_std" %in% names(ukb_analysis)) {
  prs_missing_rate <- mean(is.na(ukb_analysis$prs_sum_std))
  if (prs_missing_rate > 0.05) {
    ukb_analysis$prs_sum_std_missing <- factor(
      ifelse(is.na(ukb_analysis$prs_sum_std), "Missing", "Not Missing"),
      levels = c("Not Missing", "Missing")
    )
  }
  prs_med <- median(ukb_analysis$prs_sum_std, na.rm = TRUE)
  ukb_analysis$prs_sum_std <- ifelse(is.na(ukb_analysis$prs_sum_std), prs_med, ukb_analysis$prs_sum_std)

  ukb_analysis <- ukb_analysis %>%
    mutate(
      prs_tertile = ntile(prs_sum_std, 3),
      prs_tertile = factor(
        dplyr::recode(prs_tertile, `1` = "T1_Low", `2` = "T2_Medium", `3` = "T3_High"),
        levels = c("T1_Low", "T2_Medium", "T3_High")
      )
    )
}


# ==================== Step 9 | Finalize & Save Main Analysis Dataset ====================
# 作用：统一 factor 类型，保存主分析数据集

ukb_analysis <- ukb_analysis %>%
  mutate(
    mm_group              = factor(ifelse(event == 1, "Incident MM", "No MM"),
                                   levels = c("No MM", "Incident MM")),
    sex                   = factor(sex),
    ethnic                = factor(ethnic),
    income                = factor(income),
    education_college     = factor(education_college),
    smoking               = factor(smoking),
    drinking_frequency    = factor(drinking_frequency),
    sleep_duration_cat    = factor(sleep_duration_cat),
    ipaq_activity_group   = factor(ipaq_activity_group, levels = c("Low", "Middle", "High")),
    baseline_cvd          = factor(baseline_cvd,          levels = c("No", "Yes")),
    baseline_t2d          = factor(baseline_t2d,          levels = c("No", "Yes")),
    baseline_hypertension = factor(baseline_hypertension, levels = c("No", "Yes")),
    family_has_cancer     = factor(family_has_cancer,     levels = c("No", "Yes")),
    prs_tertile           = factor(prs_tertile,           levels = c("T1_Low", "T2_Medium", "T3_High"))
  )

cat("Final baseline dataset (PheWAS-aligned):\n")
cat("  N =",               nrow(ukb_analysis), "\n")
cat("  Incident MM =",     sum(ukb_analysis$event == 1, na.rm = TRUE), "\n")
cat("  Controls    =",     sum(ukb_analysis$event == 0, na.rm = TRUE), "\n")
cat("  Kept biomarkers =", length(kept_biomarkers), "\n\n")

saveRDS(ukb_analysis, file.path(PATH_PROCESSED, "ukb_analysis.rds"))
cat("[OK] Saved: ukb_analysis.rds ->", PATH_PROCESSED, "\n\n")


# ==================== Step 10 | Sensitivity Analysis Datasets ====================
# 作用：基于 ukb_analysis 生成两个敏感性分析数据集

## -------------------- Step 10.1 | 2-Year Exclusion --------------------
ukb_analysis_2year <- ukb_analysis %>%
  filter(!(event == 1 & followup_time > 0 & followup_time < 2))

saveRDS(ukb_analysis_2year, file.path(PATH_PROCESSED, "ukb_analysis_2year_exclusion.rds"))
cat("[OK] Saved: ukb_analysis_2year_exclusion.rds ->", PATH_PROCESSED, "\n")
cat("  N =", nrow(ukb_analysis_2year), " events =", sum(ukb_analysis_2year$event == 1), "\n\n")

## -------------------- Step 10.2 | Fine-Gray (Competing Risk) --------------------
ukb_analysis_fine_gray <- ukb_analysis %>%
  mutate(
    fg_event = case_when(
      event == 1                                                        ~ 1,
      event == 0 & !is.na(death_date) & death_date <= followup_end     ~ 2,
      TRUE                                                              ~ 0
    ),
    fg_time = followup_time
  )

saveRDS(ukb_analysis_fine_gray, file.path(PATH_PROCESSED, "ukb_analysis_fine_gray.rds"))
cat("[OK] Saved: ukb_analysis_fine_gray.rds ->", PATH_PROCESSED, "\n")
cat("  N =", nrow(ukb_analysis_fine_gray),
    " fg_event=1:", sum(ukb_analysis_fine_gray$fg_event == 1),
    " fg_event=2:", sum(ukb_analysis_fine_gray$fg_event == 2),
    " fg_event=0:", sum(ukb_analysis_fine_gray$fg_event == 0), "\n\n")


# ==================== Step 11 | Table One ====================
# 作用：生成基线特征描述性统计表，按 MM / No MM 分层

vars_ordered <- c(
  "sex", "ethnic", "education_college", "income", "age", "tdi",
  "smoking", "drinking_frequency", "sleep_duration_cat", "ipaq_activity_group",
  "BMI",
  "baseline_cvd", "baseline_t2d", "baseline_hypertension", "family_has_cancer",
  "prs_tertile"
)

factorVars_ordered <- c(
  "sex", "ethnic", "education_college", "income",
  "smoking", "drinking_frequency", "sleep_duration_cat", "ipaq_activity_group",
  "baseline_cvd", "baseline_t2d", "baseline_hypertension", "family_has_cancer",
  "prs_tertile"
)

vars_ordered       <- intersect(vars_ordered,       names(ukb_analysis))
factorVars_ordered <- intersect(factorVars_ordered, names(ukb_analysis))

table_one <- CreateTableOne(
  vars       = vars_ordered,
  factorVars = factorVars_ordered,
  strata     = "mm_group",
  data       = ukb_analysis,
  test       = TRUE,
  smd        = FALSE
)

cat("\nTableOne summary:\n")
print(table_one,
      showAllLevels = TRUE,
      missing       = FALSE,
      smd           = FALSE,
      formatOptions = list(big.mark = ","),
      nonnormal     = intersect(c("tdi"), vars_ordered))

table_one_matrix <- print(table_one,
                          showAllLevels = TRUE,
                          missing       = FALSE,
                          smd           = FALSE,
                          formatOptions = list(big.mark = ","),
                          nonnormal     = intersect(c("tdi"), vars_ordered),
                          printToggle   = FALSE)

write.csv(table_one_matrix, file.path(PATH_TABLE, "TableOne.csv"), row.names = TRUE)
cat("[OK] Saved: TableOne.csv ->", PATH_TABLE, "\n\n")


# ==================== Step 12 | Close QC Log ====================

cat("\nEnd time:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
sink()
close(qc_con)

cat("Part1 done. QC log written to:", qc_log_path, "\n")

# ---- Quick QC Check (terminal output only) ----
cat("===== Quick QC Check =====\n")
cat("ukb_analysis_base:    ", nrow(ukb_analysis_base),    "x", ncol(ukb_analysis_base),    "\n")
cat("ukb_analysis_bio_cc:  ", nrow(ukb_analysis_bio_cc),  "x", ncol(ukb_analysis_bio_cc),  "\n")
cat("ukb_analysis:         ", nrow(ukb_analysis),         "x", ncol(ukb_analysis),         "\n\n")

cat("Event distribution:\n")
print(table(ukb_analysis$event, useNA = "ifany"))
cat("\n")

cat("MM group distribution:\n")
print(table(ukb_analysis$mm_group, useNA = "ifany"))
cat("\n")

cat("Missing values in final dataset (top 20):\n")
print(sort(colSums(is.na(ukb_analysis)), decreasing = TRUE)[1:20])
cat("\n")

cat("Kept biomarkers:\n")
print(kept_biomarkers)
cat("\n")

cat("Fine-Gray event distribution:\n")
print(table(ukb_analysis_fine_gray$fg_event, useNA = "ifany"))
cat("\n")
