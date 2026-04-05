# ============================================================
# Biomarker trajectory plots — Figure 4 style revised
# ============================================================

setwd("~/Downloads/Claude Code MM/Part4_Trajectory_Analysis")

PATH_FIGURE <- "Part_4_Figure"
dir.create(PATH_FIGURE, showWarnings = FALSE, recursive = TRUE)

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(tibble)
})

base_font <- "sans"

# ============================================================
# 1) Category colors
# ============================================================

category_colors <- c(
  "Hematology - Count"       = "#d62728",
  "Hematology - Morphology"  = "#2ca02c",
  "Inflammation"             = "#1f77b4",
  "Kidney"                   = "#ff7f0e",
  "Protein Metabolism"       = "#9467bd",
  "Others"                   = "#8c564b"
)

category_order <- names(category_colors)

# ============================================================
# 2) Biomarker → Category mapping
# ============================================================

biomarker_category_map <- c(
  "Haematocrit"                  = "Hematology - Count",
  "Haemoglobin"                  = "Hematology - Count",
  "Red blood cell count"         = "Hematology - Count",
  "Reticulocyte count"           = "Hematology - Count",
  
  "Mean corpuscular haemoglobin" = "Hematology - Morphology",
  "Mean corpuscular volume"      = "Hematology - Morphology",
  "Mean reticulocyte volume"     = "Hematology - Morphology",
  "Mean sphered cell volume"     = "Hematology - Morphology",
  "Red blood cell width"         = "Hematology - Morphology",
  
  "Eosinophil count"             = "Inflammation",
  "Lymphocyte percentage"        = "Inflammation",
  "Monocyte count"               = "Inflammation",
  "Neutrophil count"             = "Inflammation",
  "Neutrophil percentage"        = "Inflammation",
  "White blood cell count"       = "Inflammation",
  
  "Cystatin C"                   = "Kidney",
  
  "Albumin"                      = "Protein Metabolism",
  "Albumin/Globulin ratio"       = "Protein Metabolism",
  "Total protein"                = "Protein Metabolism",
  
  "Corrected calcium"            = "Others"
)

biomarker_order <- names(biomarker_category_map) |>
  tibble(biomarker = _) |>
  mutate(category = biomarker_category_map[biomarker]) |>
  mutate(category = factor(category, levels = category_order)) |>
  arrange(category, biomarker) |>
  pull(biomarker)

# ============================================================
# 3) X-axis order
# No MM 放最左边
# ============================================================

group_order <- c("No MM", "≥11y", "8–11y", "4–7y", "0–3y")

# 分割线放在 No MM 和 MM 之间
sep_x <- 1.5

# ============================================================
# 4) Data
# ============================================================

# raw <- tribble(...)  # 保持你的原始数据

df <- raw %>%
  mutate(
    biomarker = factor(biomarker, levels = biomarker_order),
    category  = biomarker_category_map[as.character(biomarker)],
    category  = factor(category, levels = category_order),
    group_chr = as.character(group),
    group     = factor(group_chr, levels = group_order),
    is_ref    = group_chr == "No MM",
    FDR_label = ifelse(FDR < 0.01, "<0.01", sprintf("%.3f", FDR))
  )

# 统一数据层颜色
line_color   <- "#3B6FB6"
ribbon_fill  <- "#D9DFEA"
ref_line_col <- "#A8A8A8"

# ============================================================
# 5) Theme — 更像 Figure 4
# ============================================================

fig4_theme <- theme_classic(base_family = base_font, base_size = 12) +
  theme(
    panel.background = element_rect(fill = "white", color = NA),
    plot.background  = element_rect(fill = "white", color = NA),
    
    panel.grid.major.y = element_line(color = "#EDEDED", linewidth = 0.55),
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    
    axis.line.x = element_line(color = "#8E8E8E", linewidth = 0.65),
    axis.line.y = element_line(color = "#8E8E8E", linewidth = 0.65),
    axis.ticks  = element_line(color = "#8E8E8E", linewidth = 0.55),
    
    axis.text.x = element_text(size = 10, face = "bold", color = "#222222"),
    axis.text.y = element_text(size = 10, face = "bold", color = "#333333"),
    axis.title  = element_text(size = 11, face = "bold", color = "#222222"),
    
    plot.title = element_text(
      size = 14, face = "bold",
      margin = margin(b = 1)
    ),
    plot.subtitle = element_text(
      size = 10.5, face = "bold",
      margin = margin(b = 5)
    ),
    
    legend.position = "none",
    plot.margin = margin(8, 8, 6, 6)
  )

# ============================================================
# 6) Tight y-axis
# ============================================================

nice_ylim <- function(y, pad_prop = 0.02) {
  rng <- range(y, na.rm = TRUE)
  span <- diff(rng)
  
  if (!is.finite(span) || span <= 0) {
    pad <- max(abs(rng[1]) * 0.02, 0.02)
    return(c(rng[1] - pad, rng[2] + pad))
  }
  
  pad <- span * pad_prop
  c(rng[1] - pad, rng[2] + pad)
}

# ============================================================
# 7) Panel function
# ============================================================

make_panel <- function(bm, d) {
  
  d <- d %>%
    mutate(
      group_chr = as.character(group_chr),
      group = factor(group_chr, levels = group_order)
    ) %>%
    arrange(group)
  
  cat_name  <- as.character(d$category[1])
  cat_color <- category_colors[cat_name]
  sub_color <- if (isTRUE(d$sig[1])) "#D7301F" else "#6F6F6F"
  
  d_ref <- d %>% filter(group_chr == "No MM")
  d_mm  <- d %>% filter(group_chr != "No MM") %>% arrange(group)
  
  ref_y <- d_ref$mean[1]
  
  y_lim <- nice_ylim(
    c(d$mean - d$sd, d$mean + d$sd, ref_y),
    pad_prop = 0.02
  )
  
  ggplot() +
    # MM ribbon
    geom_ribbon(
      data = d_mm,
      aes(x = group, ymin = mean - sd, ymax = mean + sd, group = 1),
      fill = ribbon_fill, alpha = 0.55
    ) +
    # 分割线
    geom_vline(
      xintercept = sep_x,
      color = "#CFCFCF",
      linewidth = 0.8
    ) +
    # No MM 水平参考线
    geom_hline(
      yintercept = ref_y,
      linetype = "dashed",
      color = ref_line_col,
      linewidth = 0.8
    ) +
    # MM line
    geom_line(
      data = d_mm,
      aes(x = group, y = mean, group = 1),
      color = line_color,
      linewidth = 1.25
    ) +
    # error bars
    geom_errorbar(
      data = d,
      aes(x = group, ymin = mean - sd, ymax = mean + sd),
      width = 0.06,
      color = line_color,
      linewidth = 0.8
    ) +
    # No MM point
    geom_point(
      data = d_ref,
      aes(x = group, y = mean),
      shape = 22, size = 4.2,
      fill = "white", color = line_color, stroke = 1.2
    ) +
    # MM points
    geom_point(
      data = d_mm,
      aes(x = group, y = mean),
      shape = 21, size = 3.6,
      fill = line_color, color = "white", stroke = 0.7
    ) +
    scale_x_discrete(
      limits = group_order,
      drop = FALSE
    ) +
    scale_y_continuous(
      limits = y_lim,
      n.breaks = 4,
      expand = expansion(mult = c(0, 0))
    ) +
    labs(
      title = bm,
      subtitle = sprintf("F = %.2f, FDR = %s", d$F_stat[1], d$FDR_label[1]),
      x = "group",
      y = "mean"
    ) +
    fig4_theme +
    theme(
      plot.title = element_text(color = cat_color),
      plot.subtitle = element_text(color = sub_color)
    )
}

# ============================================================
# 8) Build panels
# ============================================================

panels <- lapply(biomarker_order, function(bm) {
  make_panel(bm, filter(df, biomarker == bm))
})

n_col <- 4
n_row <- ceiling(length(panels) / n_col)

while (length(panels) < n_row * n_col) {
  panels <- c(panels, list(patchwork::plot_spacer()))
}

final_plot <- wrap_plots(panels, ncol = n_col, nrow = n_row)

# ============================================================
# 9) Save
# ============================================================

ggsave(
  file.path(PATH_FIGURE, "biomarker_trajectory_fig4style.pdf"),
  final_plot,
  width = 16,
  height = 19,
  units = "in",
  bg = "white"
)

ggsave(
  file.path(PATH_FIGURE, "biomarker_trajectory_fig4style.png"),
  final_plot,
  width = 16,
  height = 19,
  units = "in",
  dpi = 450,
  bg = "white"
)

cat("[OK] Figure saved\n")