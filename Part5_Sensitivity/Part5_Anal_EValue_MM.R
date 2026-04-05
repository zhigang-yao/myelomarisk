# ============================================================
# Part 5 | E-value Calculation for Sensitivity Analysis
# Script type : Anal (analysis only)
# Input       : Part_5_Table/Sensitivity_Cox_Results.csv
# Output      : Part_5_Table/EValue_All_Models.csv
#               Part_5_Table/EValue_Model3.csv
# Run AFTER   : Part5_Anal_Sensitivity_MM.R
# ============================================================


# ==================== Step 0 | Preparation ====================

## -------------------- Step 0.1 | Set Working Directory --------------------
setwd("C:/Users/l1243/Desktop/Collaborative Projects A/Claude Code MM/Part5_Sensitivity")

## -------------------- Step 0.2 | Path Definitions --------------------
PATH_TABLE <- "Part_5_Table"

dir.create(PATH_TABLE, showWarnings = FALSE, recursive = TRUE)

## -------------------- Step 0.3 | Load Packages --------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
})


# ==================== Step 1 | Load Results ====================

cox_results <- read.csv(file.path(PATH_TABLE, "Sensitivity_Cox_Results.csv"),
                        stringsAsFactors = FALSE)

cat("Loaded sensitivity Cox results:\n")
cat("  Rows:", nrow(cox_results), "\n")
cat("  Successful fits:", sum(cox_results$Note == "Success", na.rm = TRUE), "\n\n")


# ==================== Step 2 | Parse HR and CI from HR_CI Column ====================

cox_results_parsed <- cox_results %>%
  filter(Note == "Success", !is.na(HR_CI)) %>%
  mutate(
    HR       = as.numeric(str_extract(HR_CI, "^[0-9.]+")),
    CI_lower = as.numeric(str_extract(HR_CI, "\\(([0-9.]+)-", group = 1)),
    CI_upper = as.numeric(str_extract(HR_CI, "-([0-9.]+)\\)", group = 1))
  )

cat("Parsed HR/CI preview:\n")
print(head(cox_results_parsed %>% select(Biomarker, Model, HR_CI, HR, CI_lower, CI_upper)))


# ==================== Step 3 | Filter Significant Results ====================

sig_results <- cox_results_parsed %>%
  filter(!is.na(P_FDR), P_FDR < 0.05)

cat("\nSignificant results (FDR < 0.05):", nrow(sig_results), "\n")


# ==================== Step 4 | E-value Calculation ====================

# E-value for an HR: RR + sqrt(RR * (RR - 1))
# For protective associations (HR < 1), convert to 1/HR first
calculate_evalue <- function(hr) {
  if (is.na(hr)) return(NA_real_)
  rr     <- if (hr < 1) 1 / hr else hr
  rr + sqrt(rr * (rr - 1))
}

if (nrow(sig_results) > 0) {

  e_value_results <- sig_results %>%
    mutate(
      E_value_point = round(sapply(HR, calculate_evalue), 2),
      # For HR > 1 use CI_lower (closer to null); for HR < 1 use CI_upper
      E_value_CI    = round(sapply(ifelse(HR < 1, CI_upper, CI_lower),
                                   calculate_evalue), 2)
    )

  # ---- Save full E-value table ----
  write.csv(e_value_results,
            file.path(PATH_TABLE, "EValue_All_Models.csv"),
            row.names = FALSE)
  cat("[OK] Saved: EValue_All_Models.csv ->", PATH_TABLE, "\n")

  # ---- Print E-value summary ----
  cat("\n=== E-values for all significant results ===\n")
  print(
    e_value_results %>%
      select(Analysis, Category, Biomarker, Model,
             HR, CI_lower, CI_upper, P_FDR_formatted,
             E_value_point, E_value_CI) %>%
      arrange(Category, Biomarker, Analysis, Model)
  )

  # ---- Model 3 results ----
  model3_results <- e_value_results %>%
    filter(Model == "Model 3") %>%
    select(Analysis, Category, Biomarker,
           HR, CI_lower, CI_upper, P_FDR_formatted,
           E_value_point, E_value_CI) %>%
    arrange(Category, Biomarker, Analysis)

  cat("\n=== E-values for Model 3 ===\n")
  print(model3_results)

  write.csv(model3_results,
            file.path(PATH_TABLE, "EValue_Model3.csv"),
            row.names = FALSE)
  cat("[OK] Saved: EValue_Model3.csv ->", PATH_TABLE, "\n")

  # ---- Summary statistics ----
  cat("\n=== E-value summary statistics ===\n")
  cat("Point estimate range:",
      round(min(e_value_results$E_value_point, na.rm = TRUE), 2), "-",
      round(max(e_value_results$E_value_point, na.rm = TRUE), 2), "\n")
  cat("CI E-value range:    ",
      round(min(e_value_results$E_value_CI,    na.rm = TRUE), 2), "-",
      round(max(e_value_results$E_value_CI,    na.rm = TRUE), 2), "\n")

  cat("\nMean E-values by category (Model 3):\n")
  category_summary <- e_value_results %>%
    filter(Model == "Model 3") %>%
    group_by(Category) %>%
    summarise(
      n              = n(),
      mean_E_value   = round(mean(E_value_point, na.rm = TRUE), 2),
      min_E_value    = round(min(E_value_point,  na.rm = TRUE), 2),
      max_E_value    = round(max(E_value_point,  na.rm = TRUE), 2),
      .groups        = "drop"
    )
  print(category_summary)

} else {
  cat("No significant results at FDR < 0.05 — E-value calculation skipped.\n")
}

cat("\n===== Part5_Anal_EValue_MM done =====\n")
cat("Tables saved to:", PATH_TABLE, "\n")
