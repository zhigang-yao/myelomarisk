# ============================================================
# Part 6 | Prediction Model - Website Parameter Generator
# Script type : Web parameter export
# Input       : data_processed/ukb_analysis.rds
# Output      : Part_6_Website/{JSON,CSV,TXT,PY}
# Run AFTER  : Part6_Anal_Prediction_MM.R
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(survival)
  library(jsonlite)
  library(readr)
})

cat("\nStarting Multiple Myeloma web calculator parameter generation...\n")

`%||%` <- function(a, b) if (!is.null(a)) a else b

## ------------------------------------------------------------
## Paths & workspace
## ------------------------------------------------------------
setwd("/Users/eurus2003/Downloads/Claude Code MM/Part6_Prediction")

PATH_PROCESSED <- "../data_processed"
PATH_WEBSITE   <- "Part_6_Website"

dir.create(PATH_WEBSITE, showWarnings = FALSE, recursive = TRUE)
cat("Output directory:", PATH_WEBSITE, "\n\n")

## ------------------------------------------------------------
## Load data
## ------------------------------------------------------------
ukb_analysis <- readRDS(file.path(PATH_PROCESSED, "ukb_analysis.rds"))
cat("Loaded ukb_analysis.rds: N =", nrow(ukb_analysis), "\n")
cat("Incident MM =", sum(ukb_analysis$event == 1, na.rm = TRUE), "\n\n")

## ------------------------------------------------------------
## Predictor definitions
## ------------------------------------------------------------
model1_vars <- c("age", "sex", "ethnic", "education_college", "income", "tdi")
model2_vars <- c(model1_vars,
                 "smoking", "drinking_frequency", "ipaq_activity_group",
                 "sleep_duration_cat", "baseline_cvd", "baseline_t2d",
                 "baseline_hypertension", "family_has_cancer", "BMI")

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

biomarkers <- unlist(target_biomarkers)
model3_vars <- intersect(c(model2_vars, biomarkers), names(ukb_analysis))
cat("Model 3 variables available:", length(model3_vars), "\n\n")

## ------------------------------------------------------------
## Prepare analysis dataset
## ------------------------------------------------------------
analysis_vars <- unique(c("f.eid", "followup_time", "event", model3_vars))
analysis_data <- ukb_analysis %>%
  select(all_of(analysis_vars)) %>%
  filter(!is.na(followup_time), !is.na(event), followup_time > 0) %>%
  filter(if_all(all_of(c("age", "sex")), ~ !is.na(.))) %>%
  filter(if_all(all_of(intersect(biomarkers, names(.))), ~ !is.na(.)))
cat("Final training sample: n =", nrow(analysis_data), "Cases =", sum(analysis_data$event), "\n\n")

## ------------------------------------------------------------
## Time horizons
## ------------------------------------------------------------
time_var  <- "followup_time"
event_var <- "event"
time_unit <- "years"

cutoff_years <- c(5, 10)
cutoff_times <- cutoff_years * ifelse(time_unit == "days", 365.25, 1)
names(cutoff_times) <- as.character(cutoff_years)
cat("Prediction horizons:", paste(cutoff_years, "years", collapse = ", "), "\n\n")

## ------------------------------------------------------------
## Helper utilities
## ------------------------------------------------------------
build_model_matrix <- function(df, vars) {
  fml <- as.formula(paste("~", paste(vars, collapse = " + ")))
  mm <- model.matrix(fml, data = df)
  if ("(Intercept)" %in% colnames(mm)) {
    mm <- mm[, setdiff(colnames(mm), "(Intercept)"), drop = FALSE]
  }
  mm
}

truncate_data <- function(data, cutoff_time) {
  data %>%
    mutate(
      followup_time_cut = pmin(.data[[time_var]], cutoff_time),
      event_cut = ifelse(.data[[time_var]] <= cutoff_time & .data[[event_var]] == 1, 1, 0)
    )
}

infer_design_mapping <- function(df, vars, mm_cols) {
  out <- vector("list", length(vars))
  names(out) <- vars
  esc_regex <- function(x) gsub("([][{}()+*^$|\\.?])", "\\\\\\1", x)
  for (v in vars) {
    if (!v %in% names(df)) {
      out[[v]] <- list(
        original_variable = v,
        type = "not_found_in_data",
        generated_columns = character(0)
      )
      next
    }
    col <- df[[v]]
    v_pat <- paste0("^", esc_regex(v))
    generated_cols <- mm_cols[grepl(v_pat, mm_cols)]
    if (is.factor(col)) {
      out[[v]] <- list(
        original_variable = v,
        type = "categorical",
        levels = levels(col),
        reference_level = levels(col)[1],
        generated_columns = generated_cols
      )
    } else if (is.character(col)) {
      lv <- sort(unique(col))
      out[[v]] <- list(
        original_variable = v,
        type = "categorical_character",
        levels = lv,
        reference_level = if (length(lv) > 0) lv[1] else NA,
        generated_columns = generated_cols
      )
    } else if (is.numeric(col) || is.integer(col)) {
      out[[v]] <- list(
        original_variable = v,
        type = "numeric",
        mean = unname(mean(col, na.rm = TRUE)),
        sd = unname(sd(col, na.rm = TRUE)),
        min = unname(min(col, na.rm = TRUE)),
        max = unname(max(col, na.rm = TRUE)),
        median = unname(median(col, na.rm = TRUE)),
        q25 = unname(quantile(col, 0.25, na.rm = TRUE)),
        q75 = unname(quantile(col, 0.75, na.rm = TRUE)),
        generated_columns = generated_cols
      )
    } else {
      out[[v]] <- list(
        original_variable = v,
        type = class(col)[1],
        generated_columns = generated_cols
      )
    }
  }
  out
}

make_testcase_risks <- function(test_df, params_obj, model_vars) {
  x_test <- build_model_matrix(test_df, model_vars)
  out <- data.frame(
    case_id = test_df$case_id,
    f.eid = test_df$f.eid,
    stringsAsFactors = FALSE
  )
  for (horizon_years in names(params_obj$baseline_models)) {
    hp <- params_obj$baseline_models[[horizon_years]]
    beta_vec <- unlist(hp$coefficients)
    beta_vec <- beta_vec[colnames(x_test)]
    beta_vec[is.na(beta_vec)] <- 0
    lp_raw <- as.numeric(x_test %*% beta_vec)
    risk <- 1 - exp(-hp$H0t * exp(lp_raw))
    out[[paste0("LP_raw_", horizon_years, "yr")]] <- lp_raw
    out[[paste0("Risk_", horizon_years, "yr")]] <- risk
    out[[paste0("Risk_", horizon_years, "yr_%")]] <- risk * 100
  }
  out
}
## ------------------------------------------------------------
## Build design matrix & final models
## ------------------------------------------------------------
cat("Building design matrix (", length(model3_vars), "columns)\n")
x_full <- build_model_matrix(analysis_data, model3_vars)
design_cols <- colnames(x_full)
cat("Design matrix size:", nrow(x_full), "x", ncol(x_full), "\n\n")

baseline_models <- list()
sanity_table <- list()
cox_formula <- as.formula(
  paste("Surv(followup_time_cut, event_cut) ~",
        paste(model3_vars, collapse = " + "))
)

for (horizon_years in cutoff_years) {
  cat("Training", horizon_years, "year model...\n")
  cutoff_time <- cutoff_times[as.character(horizon_years)]
  data_cut <- truncate_data(analysis_data, cutoff_time)

  fit <- coxph(cox_formula, data = data_cut)
  beta_vec <- coef(fit)
  lp_raw <- predict(fit, newdata = data_cut, type = "lp", reference = "zero")
  data_cut$lp_raw <- lp_raw

  bh <- basehaz(fit, centered = FALSE)
  H0t <- approx(bh$time, bh$hazard, xout = cutoff_time, rule = 2)$y
  if (is.na(H0t)) {
    stop("Unable to derive cumulative baseline hazard at ", horizon_years, " years.")
  }
  s0t <- exp(-H0t)

  pred_risk <- 1 - exp(-H0t * exp(lp_raw))
  obs_event_rate <- mean(data_cut$event_cut)

  sanity_table[[as.character(horizon_years)]] <- data.frame(
    horizon_years = horizon_years,
    observed_event_rate = obs_event_rate,
    mean_predicted_risk = mean(pred_risk),
    median_predicted_risk = median(pred_risk),
    min_predicted_risk = min(pred_risk),
    p50_predicted_risk = median(pred_risk),
    p90_predicted_risk = unname(quantile(pred_risk, 0.90)),
    p95_predicted_risk = unname(quantile(pred_risk, 0.95)),
    p99_predicted_risk = unname(quantile(pred_risk, 0.99)),
    max_predicted_risk = max(pred_risk),
    H0t = H0t,
    baseline_survival = s0t,
    n_nonzero = sum(beta_vec != 0)
  )

  baseline_models[[as.character(horizon_years)]] <- list(
    cutoff_years = horizon_years,
    cutoff_time = cutoff_time,
    time_unit = time_unit,
    baseline_survival = s0t,
    H0t = H0t,
    n_nonzero_coefficients = sum(beta_vec != 0),
    coefficients = as.list(setNames(beta_vec, names(beta_vec)))
  )

  cat("  H0(", horizon_years, "yr) =", sprintf("%.8f", H0t), "\n")
  cat("  S0(", horizon_years, "yr) =", sprintf("%.8f", s0t), "\n")
  cat("  Non-zero coefficients:", sum(beta_vec != 0), "/", length(beta_vec), "\n\n")
}

sanity_df <- bind_rows(sanity_table)

## ------------------------------------------------------------
## Reference values & design metadata
## ------------------------------------------------------------
reference_values <- colMeans(x_full)
design_mapping <- infer_design_mapping(analysis_data, model3_vars, design_cols)
## ------------------------------------------------------------
## Assemble calculator parameters
## ------------------------------------------------------------
calculator_params <- list(
  model_info = list(
    model_name = "MM Clinical + Biomarker Model",
    algorithm = "Cox proportional hazards regression",
    training_date = as.character(Sys.Date()),
    training_sample_size = nrow(analysis_data),
    training_events = sum(analysis_data$event),
    time_unit = time_unit,
    prediction_horizons_years = cutoff_years
  ),
  original_variables = model3_vars,
  design_matrix = list(
    columns = design_cols,
    n_columns = length(design_cols),
    encoding_note = "Frontend must reproduce the R model.matrix expansion so coefficient names match exactly."
  ),
  reference_values = as.list(reference_values),
  variable_mapping = design_mapping,
  baseline_models = baseline_models,
  formula = list(
    step1 = "Construct R-equivalent design matrix from user inputs.",
    step2 = "Calculate raw LP: LP_raw = sum(beta_i * X_i).",
    step3 = "Compute absolute risk: Risk(t) = 1 - exp(-H0(t) * exp(LP_raw))."
  ),
  notes = list(
    note_1 = "Do NOT center LP nor apply extra calibration slope in frontend.",
    note_2 = "Categorical encoding must match R's model.matrix().",
    note_3 = "Reference values are for UI defaults only; risk uses design-matrix columns."
  )
)

params_file <- file.path(PATH_WEBSITE, "MM_Calculator_Model3_Parameters.json")
writeLines(
  toJSON(calculator_params, pretty = TRUE, auto_unbox = TRUE, digits = 8, null = "null"),
  params_file
)
cat("Exported parameters JSON:\n", params_file, "\n")

## ------------------------------------------------------------
## Tables and reference files
## ------------------------------------------------------------
design_info <- tibble(
  design_column = design_cols,
  reference_value = as.numeric(reference_values[design_cols]),
  coefficient_5yr = as.numeric(unlist(baseline_models[["5"]]$coefficients)[design_cols]),
  coefficient_10yr = as.numeric(unlist(baseline_models[["10"]]$coefficients)[design_cols])
)
design_info_file <- file.path(PATH_WEBSITE, "MM_Calculator_DesignMatrix_Info.csv")
write_csv(design_info, design_info_file)
cat("Design-matrix info:\n", design_info_file, "\n")

var_info <- tibble(
  original_variable = names(design_mapping),
  variable_type = vapply(design_mapping, function(x) x$type %||% NA_character_, character(1)),
  reference_level = vapply(design_mapping, function(x) {
    if (!is.null(x$reference_level)) as.character(x$reference_level) else NA_character_
  }, character(1)),
  generated_columns = vapply(design_mapping, function(x) {
    cols <- x$generated_columns %||% character(0)
    if (length(cols) == 0) "" else paste(cols, collapse = " | ")
  }, character(1))
)
var_info_file <- file.path(PATH_WEBSITE, "MM_Calculator_Variables_Info.csv")
write_csv(var_info, var_info_file)
cat("Variable-info table:\n", var_info_file, "\n")

sanity_file <- file.path(PATH_WEBSITE, "MM_Calculator_Sanity_Check.csv")
write_csv(sanity_df, sanity_file)
cat("Sanity check file:\n", sanity_file, "\n")

## ------------------------------------------------------------
## Test cases for validation
## ------------------------------------------------------------
set.seed(123)
n_test <- min(10, nrow(analysis_data))
test_idx <- sample(seq_len(nrow(analysis_data)), n_test)
test_inputs <- analysis_data[test_idx, c("f.eid", model3_vars), drop = FALSE]
test_inputs$case_id <- paste0("TestCase_", seq_len(n_test))
test_inputs <- test_inputs[, c("case_id", "f.eid", model3_vars)]
test_outputs <- make_testcase_risks(test_inputs, calculator_params, model3_vars)

test_input_file <- file.path(PATH_WEBSITE, "MM_Calculator_TestCases_Inputs.csv")
test_output_file <- file.path(PATH_WEBSITE, "MM_Calculator_TestCases_Expected_Outputs.csv")
write_csv(test_inputs, test_input_file)
write_csv(test_outputs, test_output_file)
cat("Test cases exported (inputs and expected outputs).\n")
## ------------------------------------------------------------
## README & Python example
## ------------------------------------------------------------
readme_text <- paste0(
  "======================================================================\n",
  "Multiple Myeloma Prediction Calculator - Technical Documentation\n",
  "======================================================================\n\n",
  "OVERVIEW\n",
  "--------\n",
  "Model 3 (Clinical + Biomarkers) risk calculator trained on the UK Biobank cohort.\n\n",
  "FILES\n",
  "-----\n",
  "1. MM_Calculator_Model3_Parameters.json\n",
  "2. MM_Calculator_DesignMatrix_Info.csv\n",
  "3. MM_Calculator_Variables_Info.csv\n",
  "4. MM_Calculator_Sanity_Check.csv\n",
  "5. MM_Calculator_TestCases_Inputs.csv\n",
  "6. MM_Calculator_TestCases_Expected_Outputs.csv\n",
  "7. README_MMW_Calculator.txt\n",
  "8. calculator_example.py\n\n",
  "HORIZONS\n",
  "--------\n",
  paste0(sapply(cutoff_years, function(y) {
    hp <- baseline_models[[as.character(y)]]
    paste0(
      y, "-year: H0 = ", sprintf("%.8f", hp$H0t),
      ", S0 = ", sprintf("%.8f", hp$baseline_survival),
      ", nonzero = ", hp$n_nonzero_coefficients, "\n"
    )
  }), collapse = "")
)
readme_file <- file.path(PATH_WEBSITE, "README_MMW_Calculator.txt")
writeLines(readme_text, readme_file)
cat("README generated:\n", readme_file, "\n\n")

python_sample_entries <- lapply(model3_vars, function(var) {
  mapping <- design_mapping[[var]]
  line <- NULL
  if (is.null(mapping)) {
    return(NULL)
  }
  var_type <- mapping$type %||% "numeric"
  if (var_type %in% c("numeric", "integer")) {
    mean_val <- mapping$mean %||% 0
    mean_val <- ifelse(is.na(mean_val), 0, mean_val)
    line <- sprintf("        '%s': %.3f,", var, mean_val)
  } else if (grepl("categorical", var_type)) {
    level <- mapping$reference_level
    if (is.null(level) || is.na(level) || level == "") {
      level <- mapping$levels[1] %||% "Reference"
    }
    level <- gsub("'", "\\\\'", level)
    line <- sprintf("        '%s': '%s',", var, level)
  } else {
    line <- sprintf("        '%s': None,", var)
  }
  line
})

python_sample_entries <- unlist(python_sample_entries)

python_example_lines <- c(
  "#!/usr/bin/env python3",
  "import json",
  "import math",
  "",
  "class MultipleMyelomaRiskCalculator:",
  "    \"\"\"Cox-based calculator that mirrors the UK Biobank R model.\"\"\"",
  "",
  "    def __init__(self, params_path):",
  "        \"\"\"Load R-exported parameters.\"\"\"",
  "        with open(params_path, 'r') as f:",
  "            params = json.load(f)",
  "        self.coeffs = {",
  "            '5': params['baseline_models']['5']['coefficients'],",
  "            '10': params['baseline_models']['10']['coefficients']",
  "        }",
  "        self.h0 = {",
  "            '5': params['baseline_models']['5']['H0t'],",
  "            '10': params['baseline_models']['10']['H0t']",
  "        }",
  "        self.var_mapping = params['variable_mapping']",
  "",
  "    def calculate_risk(self, user_input):",
  "        \"\"\"Return absolute risk for 5 and 10 years.\"\"\"",
  "        results = {}",
  "        for horizon in ['5', '10']:",
  "            lp_raw = 0.0",
  "            coeffs = self.coeffs[horizon]",
  "            for var_name, value in user_input.items():",
  "                mapping = self.var_mapping.get(var_name)",
  "                if mapping is None:",
  "                    continue",
  "                var_type = mapping.get('type', '')",
  "                if var_type in ('numeric', 'integer'):",
  "                    if var_name in coeffs:",
  "                        lp_raw += coeffs[var_name] * float(value)",
  "                elif 'categorical' in var_type:",
  "                    design_col = f\"{var_name}{value}\"",
  "                    lp_raw += coeffs.get(design_col, 0.0)",
  "            abs_risk = 1.0 - math.exp(-self.h0[horizon] * math.exp(lp_raw))",
  "            results[f'{horizon}yr_lp'] = round(lp_raw, 6)",
  "            results[f'{horizon}yr_risk_percent'] = round(abs_risk * 100, 2)",
  "        return results",
  "",
  "if __name__ == '__main__':",
  "    calc = MultipleMyelomaRiskCalculator('MM_Calculator_Model3_Parameters.json')",
  "    # Sample user input; categorical labels must match R levels.",
  "    sample_user = {",
  python_sample_entries,
  "    }",
  "    risk_output = calc.calculate_risk(sample_user)",
  "    for horizon in ['5', '10']:",
  "        print(f\"{horizon}-year risk: {risk_output[f'{horizon}yr_risk_percent']}% (LP={risk_output[f'{horizon}yr_lp']})\")"
)

python_example <- paste(python_example_lines, collapse = "\n")
python_file <- file.path(PATH_WEBSITE, "calculator_example.py")
writeLines(python_example, python_file)
cat("Python example script:\n", python_file, "\n\n")
## ------------------------------------------------------------
## Frontend support JSONs
## ------------------------------------------------------------
cat("Generating frontend support JSON files...\n")
temp_data <- analysis_data %>% mutate(case_id = paste0("ID_", seq_len(nrow(.))))
cohort_risks <- make_testcase_risks(temp_data, calculator_params, model3_vars)

age_col <- "age"
sex_col <- "sex"
age_sex_baseline <- temp_data %>%
  select(f.eid, all_of(age_col), all_of(sex_col)) %>%
  bind_cols(cohort_risks %>% select(LP_raw_5yr, Risk_5yr, LP_raw_10yr, Risk_10yr)) %>%
  mutate(age_group = case_when(
    .data[[age_col]] < 50 ~ "<50",
    .data[[age_col]] < 55 ~ "50-54",
    .data[[age_col]] < 60 ~ "55-59",
    .data[[age_col]] < 65 ~ "60-64",
    .data[[age_col]] < 70 ~ "65-69",
    TRUE ~ ">=70"
  ))

baseline_table <- age_sex_baseline %>%
  group_by(.data[[sex_col]], age_group) %>%
  summarise(
    mean_risk_5yr = round(mean(Risk_5yr, na.rm = TRUE) * 100, 3),
    mean_risk_10yr = round(mean(Risk_10yr, na.rm = TRUE) * 100, 3),
    n = n(),
    .groups = "drop"
  )
writeLines(
  toJSON(baseline_table, pretty = TRUE, auto_unbox = TRUE, digits = 8),
  file.path(PATH_WEBSITE, "Frontend_AgeSex_Baseline.json")
)

health_score_cutoffs <- quantile(cohort_risks$LP_raw_10yr, probs = c(1/3, 2/3), na.rm = TRUE)
score_data <- cohort_risks %>%
  mutate(
    health_score = -LP_raw_10yr,
    risk_level = cut(
      health_score,
      breaks = c(-Inf, sort(health_score_cutoffs), Inf),
      labels = c("High", "Intermediate", "Low")
    )
  )
score_summary <- score_data %>%
  group_by(risk_level) %>%
  summarise(
    health_score_min = min(health_score, na.rm = TRUE),
    health_score_max = max(health_score, na.rm = TRUE),
    risk_10yr_min = min(Risk_10yr, na.rm = TRUE) * 100,
    risk_10yr_max = max(Risk_10yr, na.rm = TRUE) * 100,
    .groups = "drop"
  )
frontend_support <- list(
  cutoffs = list(
    cutoff_1 = round(health_score_cutoffs[1], 6),
    cutoff_2 = round(health_score_cutoffs[2], 6)
  ),
  risk_levels = score_summary
)
writeLines(
  toJSON(frontend_support, pretty = TRUE, auto_unbox = TRUE, digits = 8),
  file.path(PATH_WEBSITE, "Frontend_RiskLevel_Support.json")
)
cat("Frontend support JSONs written.\n")

km_readme <- paste0(
  "======================================================================\n",
  "KM 曲线前端部署说明\n",
  "======================================================================\n\n",
  "目的\n",
  "----\n",
  "使用导出的 KM 支持数据在网页端呈现三条风险分层的 KM 曲线，帮助用户直观比较自身的 5/10 年发病概率。\n\n",
  "输出文件\n",
  "----\n",
  "1. 前端整体支持数据：Frontend_KM_Support.json\n",
  "   - risk_level_summary：每个风险组对应的 LP_raw、5/10 年风险区间\n",
  "   - cutoffs：health_score tertile，对应 high/intermediate/low 的划分规则\n",
  "   - km_curves：每个组的 (time, incidence_percent) 坐标，可直接绘图\n",
  "2. 单独 KM 曲线坐标：Frontend_KMCurves_Coordinates.json\n",
  "   - 每个 risk_level 对应的一组坐标，用于直接驱动折线图\n\n",
  "前端流程建议\n",
  "--------\n",
  "1. 从 Calculator_Model3_Parameters.json 计算用户的 LP_raw_10yr，并转化为 health_score = -LP_raw_10yr。\n",
  "2. 使用 Frontend_KM_Support.json 中的 cutoffs (cutoff_1, cutoff_2) 将 health_score 映射到 high/intermediate/low risk。\n",
  "3. 渲染 KM 曲线时，以 time 作为 x 轴、incidence_percent 作为 y 轴；分别绘制 km_curves 中的每组坐标。\n",
  "4. 高亮显示用户所属风险组的曲线（加粗、图例标记或附加标签），并在图表旁展示该组的 5/10 年风险区间。\n",
  "5. 可以借助 risk_level_summary 生成一张表格/说明，展示每组具体的 LP_raw 和风险范围，增强可解释性。\n\n",
  "提示\n",
  "----\n",
  "- KM 曲线使用的是 risk_level 字段（High/Intermediate/Low），请确保 chart legend 与 JSON 中的名称一致。\n",
  "- 用户的 risk_level 与运行模型时的 health_score 分位点一致，前端应固定使用 JSON 中的 cutoffs，避免硬编码条目值。\n",
  "- 推荐在图表下方加入文字说明，引用 Frontend_KM_Support.json$metadata 中的 interpretation 和 display_recommendation。\n"
)
km_readme_file <- file.path(PATH_WEBSITE, "README_KM_Curve.txt")
writeLines(km_readme, km_readme_file)
cat("KM curve README:", km_readme_file, "\n")

cat("\nWeb parameter generation complete.\n")
