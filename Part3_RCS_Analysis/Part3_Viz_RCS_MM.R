# ============================================================
# Part 3 | Restricted Cubic Splines — visualization
# Script type : Viz (visualization only)
# Input       : data_processed/rcs_raw_results.rds
#               data_processed/rcs_zscore_results.rds
# Output      : Part_3_Figure/RCS_Model3_MultiPanels_raw.{png,pdf}
#               Part_3_Figure/RCS_Model3_MultiPanels_zscore.{png,pdf}
# Run AFTER   : Part3_Anal_RCS_MM.R
# ============================================================


# ==================== Step 0 | Preparation ====================

## -------------------- Step 0.1 | Set Working Directory --------------------
setwd("C:/Users/l1243/Desktop/Collaborative Projects A/Claude Code MM/Part3_RCS_Analysis")

## -------------------- Step 0.2 | Path Definitions --------------------
PATH_PROCESSED <- "../data_processed"
PATH_FIGURE    <- "Part_3_Figure"

dir.create(PATH_FIGURE, showWarnings = FALSE, recursive = TRUE)

## -------------------- Step 0.3 | Load Packages --------------------
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(cowplot)
  library(dplyr)
})


# ==================== Step 1 | Load RCS Results ====================

rcs_raw <- readRDS(file.path(PATH_PROCESSED, "rcs_raw_results.rds"))
rcs_z   <- readRDS(file.path(PATH_PROCESSED, "rcs_zscore_results.rds"))

cat("Loaded RCS results:\n")
cat("  Raw   : ", length(rcs_raw$results), "biomarkers\n")
cat("  Z-score: ", length(rcs_z$results),  "biomarkers\n\n")


# ==================== Step 2 | Helper Functions ====================

## -------------------- Step 2.1 | Name Lookups --------------------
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

## -------------------- Step 2.2 | P-value Formatting --------------------
fmt_p <- function(p) {
  if (is.na(p))     return("= NA")
  if (p < 1e-16)    return("< 1e-16")
  if (p < 0.001)    return(paste0("= ", formatC(p, format = "e", digits = 2)))
  paste0("= ", formatC(p, format = "f", digits = 3))
}

## -------------------- Step 2.3 | Category Colours --------------------
# Keys match the display names (after pretty_cat conversion)
category_colors <- c(
  "Hematology - Count"       = "#d62728",
  "Hematology - Morphology"  = "#2ca02c",
  "Inflammation"             = "#1f77b4",
  "Kidney"                   = "#ff7f0e",
  "Protein Metabolism"       = "#9467bd",
  "Others"                   = "#8c564b"
)

## -------------------- Step 2.4 | Nature-Style Theme --------------------
theme_nature <- function(base_size = 12) {
  theme_minimal(base_size = base_size) +
    theme(
      panel.grid.major  = element_blank(),
      panel.grid.minor  = element_blank(),
      axis.line         = element_line(color = "black", linewidth = 0.4),
      axis.ticks        = element_line(color = "black", linewidth = 0.4),
      plot.title        = element_text(face = "bold", size = base_size + 1),
      plot.subtitle     = element_text(size = base_size - 1, color = "grey20", lineheight = 1.05),
      strip.text        = element_text(face = "bold"),
      legend.position   = "none",
      plot.margin       = margin(6, 6, 6, 6)
    )
}


# ==================== Step 3 | Single Panel Plot Function ====================

plot_rcs_curve <- function(rcs_obj, use_raw_axis = TRUE) {

  df         <- rcs_obj$curve
  pretty_bm  <- pretty_name(rcs_obj$biomarker)
  cat_label  <- pretty_cat(rcs_obj$category)

  subtitle_txt <- paste0(
    "P(overall) ",   fmt_p(df$p_overall[1]),   "\n",
    "P(nonlinear) ", fmt_p(df$p_nonlinear[1])
  )

  if (use_raw_axis) {
    x_var  <- df$x_raw
    x_lab  <- pretty_bm
    dens_x <- rcs_obj$data_used$x_raw
    case_x <- rcs_obj$data_used$x_raw[rcs_obj$data_used$event == 1]
    ref_x  <- median(rcs_obj$data_used$x_raw, na.rm = TRUE)
  } else {
    x_var  <- df$x_model
    x_lab  <- paste0(pretty_bm, " (Z-score)")
    dens_x <- rcs_obj$data_used$x
    case_x <- rcs_obj$data_used$x[rcs_obj$data_used$event == 1]
    ref_x  <- 0
  }

  dens_x <- as.numeric(dens_x)[is.finite(as.numeric(dens_x))]
  case_x <- as.numeric(case_x)[is.finite(as.numeric(case_x))]

  x_min      <- min(x_var, na.rm = TRUE)
  x_max      <- max(x_var, na.rm = TRUE)
  hr_max     <- max(df$HR_upper, na.rm = TRUE)
  dens_scale <- hr_max

  # Density curve (all subjects)
  if (length(dens_x) > 10) {
    den    <- density(dens_x, na.rm = TRUE)
    den_df <- data.frame(x = den$x, dens = den$y)
    den_df <- den_df[den_df$x >= x_min & den_df$x <= x_max, , drop = FALSE]
    den_df$dens_scaled <- den_df$dens / max(den_df$dens, na.rm = TRUE) * dens_scale
  } else {
    den_df <- NULL
  }

  # Spike rug for cases
  spike_bottom <- hr_max * 1.25
  spike_top    <- hr_max * 1.30

  if (length(case_x) > 0) {
    case_x_plot <- if (length(case_x) > 500) {
      set.seed(1); sample(case_x, 500)
    } else {
      case_x
    }
    spikes_df <- data.frame(x = case_x_plot, y0 = spike_bottom, y1 = spike_top)
  } else {
    spikes_df <- NULL
  }

  ggplot() +
    { if (!is.null(den_df))
        geom_area(data = den_df, aes(x = x, y = dens_scaled),
                  fill = "#b7dfc0", alpha = 0.5) } +
    { if (!is.null(spikes_df))
        geom_segment(data = spikes_df,
                     aes(x = x, xend = x, y = y0, yend = y1),
                     inherit.aes = FALSE,
                     color = "black", alpha = 0.6, linewidth = 0.25) } +
    geom_ribbon(data = df,
                aes(x = x_var, ymin = HR_lower, ymax = HR_upper),
                fill = "grey70", alpha = 0.4, color = NA) +
    geom_line(data = df,
              aes(x = x_var, y = HR, color = cat_label),
              linewidth = 1.2) +
    geom_hline(yintercept = 1,     linetype = "dashed", color = "grey40") +
    geom_vline(xintercept = ref_x, linetype = "dotted", color = "grey30") +
    scale_color_manual(values = category_colors, guide = "none") +
    labs(title = pretty_bm, subtitle = subtitle_txt, x = x_lab,
         y = "Hazard ratio / density") +
    theme_nature(12)
}


# ==================== Step 4 | Multi-Panel Assembly Function ====================

plot_all_panels <- function(rcs_all_obj, use_raw_axis = TRUE, ncol = 4) {

  gs <- lapply(rcs_all_obj$results, plot_rcs_curve, use_raw_axis = use_raw_axis)

  panel <- wrap_plots(gs, ncol = ncol)

  # Legend panel
  legend_dummy <- ggplot(
    data.frame(
      x        = seq_along(category_colors),
      y        = seq_along(category_colors),
      Category = factor(names(category_colors), levels = names(category_colors))
    ),
    aes(x, y, color = Category)
  ) +
    geom_line(linewidth = 1.2) +
    scale_color_manual(values = category_colors) +
    guides(color = guide_legend(nrow = 1)) +
    theme_void() +
    theme(
      legend.position = "bottom",
      legend.title    = element_blank(),
      legend.text     = element_text(size = 10)
    )

  legend_grob <- cowplot::get_legend(legend_dummy)

  cowplot::plot_grid(panel, legend_grob, ncol = 1, rel_heights = c(1, 0.06)) +
    patchwork::plot_annotation(
      title    = "Nonlinear association with multiple myeloma incidence (Model 3)",
      subtitle = "Hazard ratio relative to reference (median or 0); 95% CI shown",
      theme    = theme(
        plot.title    = element_text(size = 16, face = "bold", hjust = 0),
        plot.subtitle = element_text(size = 12, hjust = 0)
      )
    )
}


# ==================== Step 5 | Save Helper ====================

save_plot <- function(p, stem, width = 16, height = 15) {
  png_path <- file.path(PATH_FIGURE, paste0(stem, ".png"))
  pdf_path <- file.path(PATH_FIGURE, paste0(stem, ".pdf"))
  ggsave(png_path, p, width = width, height = height, dpi = 300, bg = "white")
  ggsave(pdf_path, p, width = width, height = height, bg = "white")
  cat("[OK] Saved:", png_path, "\n")
  cat("[OK] Saved:", pdf_path, "\n")
}


# ==================== Step 6 | Generate & Save Raw Plots ====================

cat("===== Generating raw-scale plots =====\n")
p_raw <- plot_all_panels(rcs_raw, use_raw_axis = TRUE, ncol = 4)
save_plot(p_raw, "RCS_Model3_MultiPanels_raw")


# ==================== Step 7 | Generate & Save Z-Score Plots ====================

cat("\n===== Generating z-score-scale plots =====\n")
p_z <- plot_all_panels(rcs_z, use_raw_axis = FALSE, ncol = 4)
save_plot(p_z, "RCS_Model3_MultiPanels_zscore")

cat("\n===== Part3_Viz_RCS_MM done =====\n")
cat("Figures saved to:", PATH_FIGURE, "\n")
