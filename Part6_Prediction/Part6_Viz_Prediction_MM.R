# ============================================================
# Part 6 | Prediction Model Evaluation — visualization
# Script type : Viz (visualization only)
# Input       : data_processed/prediction_analysis_results.rds
# Output      : Part_6_Figure/MM_KM_Comparison_Matrix.{png,pdf}
#               Part_6_Figure/MM_ROC_Comparison_Panel.{png,pdf}
# Run AFTER   : Part6_Anal_Prediction_MM.R
# ============================================================


# ==================== Step 0 | Preparation ====================

## -------------------- Step 0.1 | Set Working Directory --------------------
setwd("/Users/eurus2003/Downloads/Claude Code MM/Part6_Prediction")

## -------------------- Step 0.2 | Path Definitions --------------------
PATH_PROCESSED <- "../data_processed"
PATH_FIGURE    <- "Part_6_Figure"

dir.create(PATH_FIGURE, showWarnings = FALSE, recursive = TRUE)

## -------------------- Step 0.3 | Load Packages --------------------
suppressPackageStartupMessages({
  library(ggplot2)
  library(survival)
  library(grid)
  library(gridExtra)
})


# ==================== Step 1 | Load Results ====================

pred_results     <- readRDS(file.path(PATH_PROCESSED, "prediction_analysis_results.rds"))
analysis_5yr     <- pred_results$analysis_5yr
analysis_10yr    <- pred_results$analysis_10yr
combined_km_data <- pred_results$combined_km_data

cat("Loaded prediction analysis results\n")
cat("  KM datasets:", length(combined_km_data), "\n\n")


# ==================== Step 2 | KM Incidence Plot Function ====================

create_incidence_plot <- function(km_data, display_name, cutoff_years, y_max) {
  if (is.null(km_data) || nrow(km_data) == 0) return(ggplot() + theme_void())

  fit     <- survfit(Surv(followup_time_cut, event_cut) ~ risk_group, data = km_data)
  surv_df <- data.frame(
    time      = fit$time,
    incidence = 1 - fit$surv,
    group     = rep(names(fit$strata), fit$strata)
  )
  surv_df$group <- factor(
    gsub("risk_group=", "", surv_df$group),
    levels = c("Low", "Intermediate", "High")
  )

  logrank_test <- survdiff(Surv(followup_time_cut, event_cut) ~ risk_group, data = km_data)
  p_val  <- 1 - pchisq(logrank_test$chisq, length(logrank_test$n) - 1)
  p_text <- ifelse(p_val < 0.001,
                   "Log rank P < 0.001",
                   paste0("Log rank P = ", sprintf("%.3f", p_val)))

  ggplot(surv_df, aes(x = time, y = incidence * 100, color = group)) +
    geom_step(linewidth = 1.2) +
    scale_color_manual(
      values = c("Low" = "#0173B2", "Intermediate" = "#DE8F05", "High" = "#CC78BC"),
      name   = ""
    ) +
    scale_x_continuous(limits = c(0, cutoff_years), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, y_max),         expand = c(0, 0)) +
    theme_classic() +
    theme(legend.position = "top", legend.justification = "left") +
    annotate("text", x = 0, y = y_max,
             label = p_text, hjust = -0.1, vjust = 1.3, size = 3.8) +
    labs(
      title = paste(display_name, cutoff_years, "yr"),
      x     = "Time (years)",
      y     = "Cumulative incidence (%)"
    )
}


# ==================== Step 3 | Generate & Save KM Panel ====================

cat("===== Generating KM comparison matrix =====\n")

p2_5  <- create_incidence_plot(
  combined_km_data[["Model 2: + Lifestyle & Clinical 5 year"]],
  "Clinical Model", 5, 0.35
)
p2_10 <- create_incidence_plot(
  combined_km_data[["Model 2: + Lifestyle & Clinical 10 year"]],
  "Clinical Model", 10, 0.85
)
p3_5  <- create_incidence_plot(
  combined_km_data[["Model 3: + Biomarkers 5 year"]],
  "Clinical + Biomarker Model", 5, 0.35
)
p3_10 <- create_incidence_plot(
  combined_km_data[["Model 3: + Biomarkers 10 year"]],
  "Clinical + Biomarker Model", 10, 0.85
)

km_matrix <- grid.arrange(
  p2_5, p3_5, p2_10, p3_10,
  nrow = 2, ncol = 2,
  top  = textGrob(
    "Comparison of Cumulative Incidence: Clinical vs Clinical + Biomarker",
    gp = gpar(fontsize = 14, fontface = "bold")
  )
)

ggsave(file.path(PATH_FIGURE, "MM_KM_Comparison_Matrix.png"),
       km_matrix, width = 12, height = 10, dpi = 300, bg = "white")
ggsave(file.path(PATH_FIGURE, "MM_KM_Comparison_Matrix.pdf"),
       km_matrix, width = 12, height = 10, bg = "white")
cat("[OK] Saved: MM_KM_Comparison_Matrix.{png,pdf} ->", PATH_FIGURE, "\n")


# ==================== Step 4 | ROC Plot Function ====================

plot_roc_panel <- function(roc_store, cutoff_years) {

  compute_roc_df <- function(roc_list, label) {
    if (length(roc_list) == 0) return(NULL)
    fpr_grid <- seq(0, 1, by = 0.01)
    tpr_mat  <- matrix(NA, nrow = length(roc_list), ncol = length(fpr_grid))
    for (k in seq_along(roc_list)) {
      tp <- roc_list[[k]]$TP[, 2]
      fp <- roc_list[[k]]$FP[, 2]
      tpr_mat[k, ] <- approx(fp[order(fp)], tp[order(fp)],
                              xout = fpr_grid, ties = mean, rule = 2)$y
    }
    mean_tpr <- apply(tpr_mat, 2, mean, na.rm = TRUE)
    se_tpr   <- apply(tpr_mat, 2, sd,   na.rm = TRUE) / sqrt(length(roc_list))
    data.frame(
      fpr   = fpr_grid,
      tpr   = mean_tpr,
      lower = pmax(mean_tpr - 1.96 * se_tpr, 0),
      upper = pmin(mean_tpr + 1.96 * se_tpr, 1),
      Model = label
    )
  }

  df_roc <- rbind(
    compute_roc_df(roc_store$model2, "Clinical Model"),
    compute_roc_df(roc_store$model3, "Clinical + Biomarker Model")
  )

  ggplot(df_roc, aes(x = fpr, y = tpr, color = Model, fill = Model)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey") +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.5, color = NA) +
    geom_line(linewidth = 1.2) +
    scale_color_manual(
      values = c("Clinical Model" = "#377EB8", "Clinical + Biomarker Model" = "#4DAF4A")
    ) +
    scale_fill_manual(
      values = c("Clinical Model" = "#377EB8", "Clinical + Biomarker Model" = "#4DAF4A")
    ) +
    theme_classic() +
    theme(legend.position = "bottom") +
    labs(
      title = paste(cutoff_years, "yr ROC (with 95% CI)"),
      x     = "1 - Specificity",
      y     = "Sensitivity"
    )
}


# ==================== Step 5 | Generate & Save ROC Panel ====================

cat("===== Generating ROC comparison panel =====\n")

roc_5  <- plot_roc_panel(analysis_5yr$roc_store,  5)
roc_10 <- plot_roc_panel(analysis_10yr$roc_store, 10)

roc_panel <- grid.arrange(roc_5, roc_10, ncol = 2)

ggsave(file.path(PATH_FIGURE, "MM_ROC_Comparison_Panel.png"),
       roc_panel, width = 12, height = 6, dpi = 300, bg = "white")
ggsave(file.path(PATH_FIGURE, "MM_ROC_Comparison_Panel.pdf"),
       roc_panel, width = 12, height = 6, bg = "white")
cat("[OK] Saved: MM_ROC_Comparison_Panel.{png,pdf} ->", PATH_FIGURE, "\n")

cat("\n===== Part6_Viz_Prediction_MM done =====\n")
cat("Figures saved to:", PATH_FIGURE, "\n")
