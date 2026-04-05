# ============================================================
# Part 4 | Biomarker trajectory plots — Nature Medicine style
# Script type : Viz (visualization only)
# Input       : hardcoded trajectory statistics (tribble)
# Output      : Part_4_Figure/biomarker_trajectories.{pdf,png}
# ============================================================


# ==================== Step 0 | Preparation ====================

## -------------------- Step 0.1 | Set Working Directory --------------------
setwd("~/Downloads/Claude Code MM/Part4_Trajectory_Analysis")

## -------------------- Step 0.2 | Path Definitions --------------------
PATH_FIGURE <- "Part_4_Figure"

dir.create(PATH_FIGURE, showWarnings = FALSE, recursive = TRUE)

## -------------------- Step 0.3 | Load Packages --------------------
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(tibble)
})

base_font <- "sans"


# ==================== Step 1 | Biomarker Display Order ====================
# Category order: alphabetical, Others LAST
# Within each category: alphabetical by display name

biomarker_order <- c(
  # Hematology - Count (alphabetical)
  "Haematocrit",
  "Haemoglobin",
  "Red blood cell count",
  "Reticulocyte count",

  # Hematology - Morphology (alphabetical)
  "Mean corpuscular haemoglobin",
  "Mean corpuscular volume",
  "Mean reticulocyte volume",
  "Mean sphered cell volume",
  "Red blood cell width",

  # Inflammation (alphabetical)
  "Eosinophil count",
  "Lymphocyte percentage",
  "Monocyte count",
  "Neutrophil count",
  "Neutrophil percentage",
  "White blood cell count",

  # Kidney
  "Cystatin C",

  # Protein Metabolism (alphabetical)
  "Albumin",
  "Albumin/Globulin ratio",
  "Total protein",

  # Others — always last
  "Corrected calcium"
)


# ==================== Step 2 | Data ====================
# Groups: No MM (reference) followed by MM groups ordered by proximity to diagnosis

group_order <- c("No MM", "\u226511y", "8\u201311y", "4\u20137y", "0\u20133y")

raw <- tribble(
  ~biomarker,                     ~group,         ~mean,      ~sd,      ~F_stat, ~FDR,   ~sig,

  # ---- Hematology - Count ----
  "Haematocrit",                  "No MM",        41.407, 3.526,   4.265, 0.019,  TRUE,
  "Haematocrit",                  "\u226511y",    41.745, 3.534,   4.265, 0.019,  TRUE,
  "Haematocrit",                  "8\u201311y",   41.648, 3.805,   4.265, 0.019,  TRUE,
  "Haematocrit",                  "4\u20137y",    40.866, 3.555,   4.265, 0.019,  TRUE,
  "Haematocrit",                  "0\u20133y",    40.388, 4.122,   4.265, 0.019,  TRUE,

  "Haemoglobin",                  "No MM",        14.295, 1.237,   5.178, 0.015,  TRUE,
  "Haemoglobin",                  "\u226511y",    14.453, 1.220,   5.178, 0.015,  TRUE,
  "Haemoglobin",                  "8\u201311y",   14.320, 1.152,   5.178, 0.015,  TRUE,
  "Haemoglobin",                  "4\u20137y",    14.094, 1.274,   5.178, 0.015,  TRUE,
  "Haemoglobin",                  "0\u20133y",    13.912, 1.437,   5.178, 0.015,  TRUE,

  "Red blood cell count",         "No MM",         4.553, 0.412,   5.451, 0.015,  TRUE,
  "Red blood cell count",         "\u226511y",     4.544, 0.424,   5.451, 0.015,  TRUE,
  "Red blood cell count",         "8\u201311y",    4.545, 0.481,   5.451, 0.015,  TRUE,
  "Red blood cell count",         "4\u20137y",     4.455, 0.415,   5.451, 0.015,  TRUE,
  "Red blood cell count",         "0\u20133y",     4.341, 0.499,   5.451, 0.015,  TRUE,

  "Reticulocyte count",           "No MM",         0.061, 0.040,   2.691, 0.075,  FALSE,
  "Reticulocyte count",           "\u226511y",     0.063, 0.031,   2.691, 0.075,  FALSE,
  "Reticulocyte count",           "8\u201311y",    0.060, 0.025,   2.691, 0.075,  FALSE,
  "Reticulocyte count",           "4\u20137y",     0.056, 0.023,   2.691, 0.075,  FALSE,
  "Reticulocyte count",           "0\u20133y",     0.059, 0.024,   2.691, 0.075,  FALSE,

  # ---- Hematology - Morphology ----
  "Mean corpuscular haemoglobin", "No MM",        31.464, 1.884,   1.812, 0.172,  FALSE,
  "Mean corpuscular haemoglobin", "\u226511y",    31.874, 1.602,   1.812, 0.172,  FALSE,
  "Mean corpuscular haemoglobin", "8\u201311y",   31.645, 1.981,   1.812, 0.172,  FALSE,
  "Mean corpuscular haemoglobin", "4\u20137y",    31.707, 2.042,   1.812, 0.172,  FALSE,
  "Mean corpuscular haemoglobin", "0\u20133y",    32.173, 2.214,   1.812, 0.172,  FALSE,

  "Mean corpuscular volume",      "No MM",        91.104, 4.525,   2.271, 0.113,  FALSE,
  "Mean corpuscular volume",      "\u226511y",    92.032, 4.154,   2.271, 0.113,  FALSE,
  "Mean corpuscular volume",      "8\u201311y",   91.882, 4.619,   2.271, 0.113,  FALSE,
  "Mean corpuscular volume",      "4\u20137y",    91.888, 4.662,   2.271, 0.113,  FALSE,
  "Mean corpuscular volume",      "0\u20133y",    93.337, 5.155,   2.271, 0.113,  FALSE,

  "Mean reticulocyte volume",     "No MM",       105.858, 7.695,   4.386, 0.019,  TRUE,
  "Mean reticulocyte volume",     "\u226511y",   106.550, 9.402,   4.386, 0.019,  TRUE,
  "Mean reticulocyte volume",     "8\u201311y",  107.775, 8.530,   4.386, 0.019,  TRUE,
  "Mean reticulocyte volume",     "4\u20137y",   108.541, 7.720,   4.386, 0.019,  TRUE,
  "Mean reticulocyte volume",     "0\u20133y",   110.407, 7.864,   4.386, 0.019,  TRUE,

  "Mean sphered cell volume",     "No MM",        82.774, 5.227,   2.157, 0.122,  FALSE,
  "Mean sphered cell volume",     "\u226511y",    83.072, 5.649,   2.157, 0.122,  FALSE,
  "Mean sphered cell volume",     "8\u201311y",   83.528, 5.698,   2.157, 0.122,  FALSE,
  "Mean sphered cell volume",     "4\u20137y",    83.957, 5.202,   2.157, 0.122,  FALSE,
  "Mean sphered cell volume",     "0\u20133y",    84.804, 5.088,   2.157, 0.122,  FALSE,

  "Red blood cell width",         "No MM",        13.466, 0.950,   4.277, 0.019,  TRUE,
  "Red blood cell width",         "\u226511y",    13.523, 0.938,   4.277, 0.019,  TRUE,
  "Red blood cell width",         "8\u201311y",   13.594, 0.984,   4.277, 0.019,  TRUE,
  "Red blood cell width",         "4\u20137y",    13.780, 1.123,   4.277, 0.019,  TRUE,
  "Red blood cell width",         "0\u20133y",    13.947, 1.399,   4.277, 0.019,  TRUE,

  # ---- Inflammation ----
  "Eosinophil count",             "No MM",         0.177, 0.139,   0.332, 0.802,  FALSE,
  "Eosinophil count",             "\u226511y",     0.162, 0.130,   0.332, 0.802,  FALSE,
  "Eosinophil count",             "8\u201311y",    0.169, 0.116,   0.332, 0.802,  FALSE,
  "Eosinophil count",             "4\u20137y",     0.159, 0.125,   0.332, 0.802,  FALSE,
  "Eosinophil count",             "0\u20133y",     0.169, 0.121,   0.332, 0.802,  FALSE,

  "Lymphocyte percentage",        "No MM",        28.806, 7.318,   4.104, 0.019,  TRUE,
  "Lymphocyte percentage",        "\u226511y",    28.153, 7.481,   4.104, 0.019,  TRUE,
  "Lymphocyte percentage",        "8\u201311y",   29.030, 7.996,   4.104, 0.019,  TRUE,
  "Lymphocyte percentage",        "4\u20137y",    30.423, 8.642,   4.104, 0.019,  TRUE,
  "Lymphocyte percentage",        "0\u20133y",    31.121, 8.093,   4.104, 0.019,  TRUE,

  "Monocyte count",               "No MM",         0.481, 0.204,   0.716, 0.571,  FALSE,
  "Monocyte count",               "\u226511y",     0.497, 0.189,   0.716, 0.571,  FALSE,
  "Monocyte count",               "8\u201311y",    0.467, 0.182,   0.716, 0.571,  FALSE,
  "Monocyte count",               "4\u20137y",     0.492, 0.416,   0.716, 0.571,  FALSE,
  "Monocyte count",               "0\u20133y",     0.470, 0.178,   0.716, 0.571,  FALSE,

  "Neutrophil count",             "No MM",         4.233, 1.397,   2.778, 0.073,  FALSE,
  "Neutrophil count",             "\u226511y",     4.183, 1.374,   2.778, 0.073,  FALSE,
  "Neutrophil count",             "8\u201311y",    4.107, 1.464,   2.778, 0.073,  FALSE,
  "Neutrophil count",             "4\u20137y",     3.928, 1.385,   2.778, 0.073,  FALSE,
  "Neutrophil count",             "0\u20133y",     3.702, 1.501,   2.778, 0.073,  FALSE,

  "Neutrophil percentage",        "No MM",        60.898, 8.353,   4.037, 0.019,  TRUE,
  "Neutrophil percentage",        "\u226511y",    61.469, 8.248,   4.037, 0.019,  TRUE,
  "Neutrophil percentage",        "8\u201311y",   60.576, 9.031,   4.037, 0.019,  TRUE,
  "Neutrophil percentage",        "4\u20137y",    59.081,10.436,   4.037, 0.019,  TRUE,
  "Neutrophil percentage",        "0\u20133y",    57.837,10.193,   4.037, 0.019,  TRUE,

  "White blood cell count",       "No MM",         6.883, 1.852,   1.798, 0.172,  FALSE,
  "White blood cell count",       "\u226511y",     6.741, 1.674,   1.798, 0.172,  FALSE,
  "White blood cell count",       "8\u201311y",    6.685, 1.730,   1.798, 0.172,  FALSE,
  "White blood cell count",       "4\u20137y",     6.562, 1.732,   1.798, 0.172,  FALSE,
  "White blood cell count",       "0\u20133y",     6.245, 1.735,   1.798, 0.172,  FALSE,

  # ---- Kidney ----
  "Cystatin C",                   "No MM",         0.906, 0.168,   3.034, 0.057,  FALSE,
  "Cystatin C",                   "\u226511y",     0.950, 0.160,   3.034, 0.057,  FALSE,
  "Cystatin C",                   "8\u201311y",    0.966, 0.174,   3.034, 0.057,  FALSE,
  "Cystatin C",                   "4\u20137y",     0.947, 0.152,   3.034, 0.057,  FALSE,
  "Cystatin C",                   "0\u20133y",     1.011, 0.216,   3.034, 0.057,  FALSE,

  # ---- Protein Metabolism ----
  "Albumin",                      "No MM",        45.263, 2.581,   3.715, 0.025,  TRUE,
  "Albumin",                      "\u226511y",    44.644, 2.649,   3.715, 0.025,  TRUE,
  "Albumin",                      "8\u201311y",   44.789, 2.676,   3.715, 0.025,  TRUE,
  "Albumin",                      "4\u20137y",    44.152, 2.999,   3.715, 0.025,  TRUE,
  "Albumin",                      "0\u20133y",    43.844, 2.793,   3.715, 0.025,  TRUE,

  "Albumin/Globulin ratio",       "No MM",         1.691, 0.255,   2.558, 0.083,  FALSE,
  "Albumin/Globulin ratio",       "\u226511y",     1.600, 0.348,   2.558, 0.083,  FALSE,
  "Albumin/Globulin ratio",       "8\u201311y",    1.601, 0.338,   2.558, 0.083,  FALSE,
  "Albumin/Globulin ratio",       "4\u20137y",     1.540, 0.414,   2.558, 0.083,  FALSE,
  "Albumin/Globulin ratio",       "0\u20133y",     1.494, 0.480,   2.558, 0.083,  FALSE,

  "Total protein",                "No MM",        72.523, 4.030,   4.014, 0.019,  TRUE,
  "Total protein",                "\u226511y",    73.611, 5.113,   4.014, 0.019,  TRUE,
  "Total protein",                "8\u201311y",   73.802, 5.283,   4.014, 0.019,  TRUE,
  "Total protein",                "4\u20137y",    74.660, 7.034,   4.014, 0.019,  TRUE,
  "Total protein",                "0\u20133y",    76.129, 8.501,   4.014, 0.019,  TRUE,

  # ---- Others (always last) ----
  "Corrected calcium",            "No MM",         2.273, 0.080,   1.610, 0.206,  FALSE,
  "Corrected calcium",            "\u226511y",     2.274, 0.076,   1.610, 0.206,  FALSE,
  "Corrected calcium",            "8\u201311y",    2.279, 0.080,   1.610, 0.206,  FALSE,
  "Corrected calcium",            "4\u20137y",     2.288, 0.095,   1.610, 0.206,  FALSE,
  "Corrected calcium",            "0\u20133y",     2.294, 0.090,   1.610, 0.206,  FALSE
)

df <- raw %>%
  mutate(
    biomarker = factor(biomarker, levels = biomarker_order),
    group     = factor(group,     levels = group_order),
    is_ref    = group == "No MM",
    FDR_label = ifelse(FDR < 0.01, "<0.01", as.character(FDR))
  )

sep_x     <- 1.5   # vertical separator between No MM and MM groups
dot_color <- "#3A6EA5"


# ==================== Step 3 | Theme ====================

nm_theme <- theme_classic(base_family = base_font, base_size = 8) +
  theme(
    plot.background    = element_rect(fill = "white", color = NA),
    panel.background   = element_rect(fill = "white", color = NA),
    panel.grid.major.y = element_line(color = "#eeeeee", linewidth = 0.3),
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    axis.line          = element_line(color = "#aaaaaa", linewidth = 0.35),
    axis.ticks         = element_line(color = "#aaaaaa", linewidth = 0.3),
    axis.ticks.length  = unit(2.5, "pt"),
    axis.text.x        = element_text(color = "#333333", size = 6),
    axis.text.y        = element_text(color = "#555555", size = 6),
    axis.title         = element_blank(),
    plot.title         = element_text(size = 7, face = "bold", color = "#1a1a1a",
                                      margin = margin(b = 1)),
    plot.subtitle      = element_text(size = 6, margin = margin(b = 2)),
    plot.margin        = margin(6, 8, 4, 6),
    legend.position    = "none"
  )


# ==================== Step 4 | Single Panel Function ====================

make_panel <- function(bm, d) {
  f_val     <- d$F_stat[1]
  fdr_l     <- d$FDR_label[1]
  sig       <- d$sig[1]
  sub_color <- if (sig) "#B03A2E" else "#888888"
  sub_label <- sprintf("F = %.2f,  FDR = %s", f_val, fdr_l)

  d_ref <- filter(d, is_ref)
  d_mm  <- filter(d, !is_ref)
  ref_y <- d_ref$mean

  ggplot(d, aes(x = group, y = mean)) +
    geom_ribbon(
      data = d_mm,
      aes(x = group, ymin = mean - sd, ymax = mean + sd, group = 1),
      fill = dot_color, alpha = 0.10, inherit.aes = FALSE
    ) +
    geom_vline(xintercept = sep_x, color = "#dddddd", linewidth = 0.45) +
    geom_hline(yintercept = ref_y, linetype = "dashed",
               color = "#aaaaaa", linewidth = 0.35) +
    geom_line(data = d_mm, aes(group = 1),
              color = dot_color, linewidth = 0.85) +
    geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd),
                  width = 0.1, color = dot_color,
                  linewidth = 0.35, alpha = 0.55) +
    geom_point(data = d_ref, shape = 22, size = 2.8,
               fill = "white", color = dot_color, stroke = 1.1) +
    geom_point(data = d_mm, shape = 21, size = 2.4,
               fill = dot_color, color = "white", stroke = 0.6) +
    scale_x_discrete(limits = group_order) +
    scale_y_continuous(n.breaks = 4) +
    labs(title = bm, subtitle = sub_label) +
    nm_theme +
    theme(plot.subtitle = element_text(color = sub_color, size = 6))
}


# ==================== Step 5 | Build & Assemble Panels ====================

panels <- setNames(
  lapply(biomarker_order, function(bm) {
    make_panel(bm, filter(df, biomarker == bm))
  }),
  biomarker_order
)

n_col      <- 4
n_bm       <- length(biomarker_order)          # 20
n_row      <- ceiling(n_bm / n_col)            # 5
panel_list <- panels[biomarker_order]

# Pad to full grid if needed
while (length(panel_list) < n_row * n_col)
  panel_list <- c(panel_list, list(patchwork::plot_spacer()))

final_plot <- patchwork::wrap_plots(panel_list, ncol = n_col, nrow = n_row)


# ==================== Step 6 | Save ====================

png_path <- file.path(PATH_FIGURE, "biomarker_trajectories.png")
pdf_path <- file.path(PATH_FIGURE, "biomarker_trajectories.pdf")

ggsave(pdf_path, final_plot, width = 14, height = 17, units = "in")
ggsave(png_path, final_plot, width = 14, height = 17, units = "in",
       dpi = 300, bg = "white")

cat("[OK] Saved:", png_path, "\n")
cat("[OK] Saved:", pdf_path, "\n")
