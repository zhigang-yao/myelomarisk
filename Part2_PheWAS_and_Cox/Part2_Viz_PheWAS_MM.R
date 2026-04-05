# ============================================================
# Part 2 | PheWAS-style biomarker scan for incident MM
# Script type : Viz (visualization only)
# Input       : data_processed/phewas_m3.rds
#               data_processed/phewas_results.rds   (optional)
# Output      : Part_2_Figure/*.png / *.pdf
# Run AFTER   : Anal_PheWAS_Cox_MM.R
# ============================================================


# ==================== Step 0 | Preparation ====================

## -------------------- Step 0.1 | Set Working Directory --------------------
setwd("C:/Users/l1243/Desktop/Collaborative Projects A/Claude Code MM/Part2_PheWAS_and_Cox")

## -------------------- Step 0.2 | Path Definitions --------------------
PATH_PROCESSED <- "../data_processed"
PATH_FIGURE    <- "Part_2_Figure"

dir.create(PATH_FIGURE, showWarnings = FALSE, recursive = TRUE)

## -------------------- Step 0.3 | Load Packages --------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(forcats)
  library(stringr)
  library(ggrepel)
  library(scales)
  library(grid)
  library(tibble)
})

## -------------------- Step 0.4 | Global Parameters --------------------
missing_threshold <- 0.20

system_levels <- c(
  "Hematology - Count",
  "Hematology - Morphology",
  "Hepatobiliary",
  "Inflammation",
  "Kidney",
  "Lipid/Nutrition",
  "Protein Metabolism",
  "Others"
)

# 伪断轴（压缩映射）参数
y_break_start <- 6      # 正常区域上限
y_shrink      <- 0.18   # 压缩比，越小上段越紧


# ==================== Step 1 | Load Results ====================

phewas_m3      <- readRDS(file.path(PATH_PROCESSED, "phewas_m3.rds"))
phewas_results <- readRDS(file.path(PATH_PROCESSED, "phewas_results.rds"))

cat("Loaded phewas_m3: N rows =", nrow(phewas_m3), "\n")
cat("FDR-significant biomarkers (Model 3):", sum(phewas_m3$sig_fdr, na.rm = TRUE), "\n\n")


# ==================== Step 2 | Helper Functions ====================

## -------------------- Step 2.1 | Pretty Biomarker Labels --------------------
pretty_biomarker_name <- function(x) {
  x <- str_replace_all(x, "_", " ")
  x <- str_to_title(x)
  x <- str_replace_all(x, "\\bC Reactive Protein\\b",     "C-Reactive Protein")
  x <- str_replace_all(x, "\\bHdl Cholesterol\\b",        "HDL Cholesterol")
  x <- str_replace_all(x, "\\bLdl Direct\\b",             "Direct LDL Cholesterol")
  x <- str_replace_all(x, "\\bIgf 1\\b",                  "IGF-1")
  x <- str_replace_all(x, "\\bShbg\\b",                   "SHBG")
  x <- str_replace_all(x, "\\bAlbumin Globulin Ratio\\b", "Albumin/Globulin Ratio")
  x
}

## -------------------- Step 2.2 | Y-axis Compression --------------------
compress_y <- function(y, b0 = y_break_start, s = y_shrink) {
  ifelse(y <= b0, y, b0 + (y - b0) * s)
}


# ==================== Step 3 | Basic Plot Data Preparation ====================

plot_df_basic <- phewas_m3 %>%
  filter(note == "Success", !is.na(logfdr)) %>%
  arrange(system, p_fdr) %>%
  mutate(
    biomarker_plot = factor(biomarker, levels = unique(biomarker)),
    biomarker_full = pretty_biomarker_name(biomarker)
  )


# ==================== Step 4 | Figure 1 — Main Scan Plot ====================
# 横轴：biomarker；纵轴：-log10(FDR)；颜色：系统；形状：是否显著

p_main <- ggplot(plot_df_basic, aes(x = biomarker_plot, y = logfdr, color = system)) +
  geom_point(aes(shape = sig_fdr, size = abs(beta)), alpha = 0.9) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
  geom_hline(
    yintercept = -log10(0.05 / sum(!is.na(plot_df_basic$p_fdr))),
    linetype = "dotted",
    color = "red"
  ) +
  scale_shape_manual(values = c(`TRUE` = 17, `FALSE` = 16)) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x    = element_text(angle = 60, hjust = 1, vjust = 1),
    panel.grid.minor = element_blank()
  ) +
  labs(
    title    = "Biomarker-wide scan for incident multiple myeloma",
    subtitle = "Model 3; Cox regression; biomarkers standardized to 1 SD",
    x        = NULL,
    y        = expression(-log[10](FDR)),
    color    = "System",
    shape    = "FDR < 0.05",
    size     = "|beta|"
  )

ggsave(
  file.path(PATH_FIGURE, "MM_biomarker_scan_main_model3.png"),
  p_main, width = 15, height = 7, dpi = 300, bg = "white"
)
cat("[OK] Saved: MM_biomarker_scan_main_model3.png ->", PATH_FIGURE, "\n")


# ==================== Step 5 | Figure 2 — Faceted System Plot ====================
# 按生理系统分面，横轴 biomarker 按 -log10(FDR) 排序

p_facet <- ggplot(
  plot_df_basic,
  aes(x = fct_reorder(biomarker_full, logfdr), y = logfdr, color = direction)
) +
  geom_point(size = 2.8, alpha = 0.9) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
  facet_wrap(~ system, scales = "free_x", ncol = 2) +
  coord_flip() +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor  = element_blank(),
    strip.background  = element_rect(fill = "grey95"),
    legend.position   = "top"
  ) +
  labs(
    title    = "Associations of blood biomarkers with incident MM",
    subtitle = "Model 3",
    x        = NULL,
    y        = expression(-log[10](FDR)),
    color    = "Direction"
  )

ggsave(
  file.path(PATH_FIGURE, "MM_biomarker_scan_facet_model3.png"),
  p_facet, width = 14, height = 10, dpi = 300, bg = "white"
)
cat("[OK] Saved: MM_biomarker_scan_facet_model3.png ->", PATH_FIGURE, "\n")


# ==================== Step 6 | Figure 3 — Forest Plot (Top N) ====================

top_n_forest <- min(20, nrow(plot_df_basic))

df_top <- plot_df_basic %>%
  arrange(p_fdr, p) %>%
  slice_head(n = top_n_forest) %>%
  mutate(biomarker_full = factor(biomarker_full, levels = rev(biomarker_full)))

p_forest <- ggplot(
  df_top,
  aes(x = biomarker_full, y = HR, ymin = CI_low, ymax = CI_high, color = system)
) +
  geom_pointrange() +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey50") +
  coord_flip() +
  theme_bw(base_size = 12) +
  labs(
    title    = paste0("Top ", top_n_forest, " biomarkers associated with incident MM"),
    subtitle = "Model 3",
    x        = NULL,
    y        = "Hazard ratio (95% CI) per 1 SD increase",
    color    = "System"
  )

ggsave(
  file.path(PATH_FIGURE, "MM_biomarker_forest_top_model3.png"),
  p_forest, width = 11, height = 8, dpi = 300, bg = "white"
)
cat("[OK] Saved: MM_biomarker_forest_top_model3.png ->", PATH_FIGURE, "\n")


# ==================== Step 7 | Figure 4 — Nature-Style PheWAS Plot ====================
# 特性：
#   - Y 轴为 -log10(FDR)，上方高值区采用压缩映射（伪断轴）
#   - 点大小区分 FDR 显著 / 不显著
#   - 填充色编码 HR（蓝低 → 白 1 → 橙高）
#   - X 轴按系统分组，宽度与点数成比例
#   - 显著点附标注（ggrepel）

## -------------------- Step 7.1 | Y-axis Tick Setup --------------------
y_ticks_raw  <- c(0, 1, 2, 3, 4, 5, 6, 10, 20, 30, 40)
y_ticks_raw  <- y_ticks_raw[y_ticks_raw <= max(phewas_m3$logfdr, na.rm = TRUE) + 1]
y_ticks_plot <- compress_y(y_ticks_raw)

## -------------------- Step 7.2 | Plot Data --------------------
plot_df <- phewas_m3 %>%
  filter(note == "Success", !is.na(logfdr)) %>%
  mutate(
    system          = factor(system, levels = system_levels),
    sig_fdr         = !is.na(p_fdr) & p_fdr < 0.05,
    sig_nominal     = !is.na(p)     & p     < 0.05,
    biomarker_label = pretty_biomarker_name(biomarker),
    y_raw           = logfdr,
    y_plot          = compress_y(logfdr)
  ) %>%
  arrange(system, p_fdr, p)

## -------------------- Step 7.3 | X-axis: Proportional Category Widths --------------------
count_df <- plot_df %>%
  count(system, name = "n_points") %>%
  right_join(
    tibble(system = factor(system_levels, levels = system_levels)),
    by = "system"
  ) %>%
  mutate(
    n_points   = ifelse(is.na(n_points), 0L, n_points),
    panel_width = pmax(n_points, 3) + 2,
    xmin       = lag(cumsum(panel_width), default = 0),
    xmax       = cumsum(panel_width),
    xcenter    = (xmin + xmax) / 2
  )

plot_df <- plot_df %>%
  left_join(count_df %>% select(system, xmin, xmax, xcenter, n_points), by = "system")

## -------------------- Step 7.4 | Jitter X Positions (fixed seed) --------------------
set.seed(2026)
plot_df <- plot_df %>%
  group_by(system) %>%
  mutate(
    x_jitter = if (unique(n_points) > 0) {
      runif(n(), unique(xmin) + 0.6, unique(xmax) - 0.6)
    } else {
      unique(xcenter)
    }
  ) %>%
  ungroup()

## -------------------- Step 7.5 | Label Data --------------------
# 优先标注 FDR < 0.05；回退到 nominal P < 0.05
label_df <- plot_df %>% filter(sig_fdr)

if (nrow(label_df) == 0) {
  label_df <- plot_df %>% filter(sig_nominal)
}

# 标签坐标与点坐标严格一致（直接从 plot_df 继承）
label_df <- plot_df %>%
  semi_join(label_df %>% select(biomarker, system), by = c("biomarker", "system"))

## -------------------- Step 7.6 | HR Color Scale Range --------------------
hr_limits <- quantile(plot_df$HR, probs = c(0.02, 0.98), na.rm = TRUE)
hr_min    <- floor(as.numeric(hr_limits[1]) * 10) / 10
hr_max    <- ceiling(as.numeric(hr_limits[2]) * 10) / 10

hr_breaks <- if ((hr_max - hr_min) > 0.8) {
  seq(hr_min, hr_max, by = 0.2)
} else {
  seq(hr_min, hr_max, by = 0.1)
}
hr_breaks <- unique(round(hr_breaks, 2))

## -------------------- Step 7.7 | Build Plot --------------------
p_nature <- ggplot() +

  # 交替底色（按系统宽度）
  geom_rect(
    data = count_df %>%
      mutate(fill_col = rep(c("#F5F5F5", "#ECECEC"), length.out = n())),
    aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
    inherit.aes = FALSE,
    fill  = count_df %>%
      mutate(fill_col = rep(c("#F5F5F5", "#ECECEC"), length.out = n())) %>%
      pull(fill_col),
    color = NA
  ) +

  # 非显著点（小、浅边框）
  geom_point(
    data  = plot_df %>% filter(!sig_fdr),
    aes(x = x_jitter, y = y_plot, fill = HR),
    shape  = 21,
    size   = 3.2,
    stroke = 0.35,
    color  = "#B8B8B8",
    alpha  = 0.88
  ) +

  # FDR 显著点（大、深边框）
  geom_point(
    data  = plot_df %>% filter(sig_fdr),
    aes(x = x_jitter, y = y_plot, fill = HR),
    shape  = 21,
    size   = 4.6,
    stroke = 0.75,
    color  = "#3F3F3F",
    alpha  = 0.98
  ) +

  # FDR = 0.05 阈值线
  geom_hline(
    yintercept = compress_y(-log10(0.05)),
    linetype   = "dashed",
    linewidth  = 0.8,
    color      = "#D55E5E"
  ) +

  # 标注（带连线，避免重叠）
  geom_text_repel(
    data    = label_df,
    aes(x = x_jitter, y = y_plot, label = biomarker_label),
    size              = 4.0,
    color             = "#222222",
    box.padding       = 0.45,
    point.padding     = 0.30,
    force             = 1.7,
    force_pull        = 0.15,
    max.overlaps      = Inf,
    min.segment.length = 0,
    segment.color     = alpha("#6E6E6E", 0.8),
    segment.size      = 0.34,
    seed              = 2026
  ) +

  scale_x_continuous(
    breaks = count_df$xcenter,
    labels = as.character(count_df$system),
    expand = expansion(mult = c(0.01, 0.02))
  ) +

  scale_y_continuous(
    breaks = y_ticks_plot,
    labels = y_ticks_raw,
    expand = expansion(mult = c(0.02, 0.08))
  ) +

  scale_fill_gradient2(
    low      = "#6E97C4",
    mid      = "#F2F2F2",
    high     = "#E59A7A",
    midpoint = 1,
    name     = "HR",
    limits   = c(hr_min, hr_max),
    oob      = scales::squish,
    breaks   = hr_breaks,
    labels   = function(x) sprintf("%.1f", x)
  ) +

  labs(
    title    = "PheWAS-style scan of circulating blood biomarkers for incident multiple myeloma",
    subtitle = "Points represent hazard ratios per 1-SD increase from Cox models (Model 3). Labels indicate biomarkers passing FDR < 0.05.",
    x        = NULL,
    y        = expression(-log[10](FDR)),
    caption  = paste0(
      "Colour encodes hazard ratio (HR). Dashed line: FDR = 0.05 threshold. ",
      "Biomarkers with missingness > ", missing_threshold * 100,
      "% excluded before complete-case analysis. ",
      "Upper y-axis values are compressed for visual clarity."
    )
  ) +

  theme_classic(base_size = 15) +
  theme(
    plot.title       = element_text(size = 18, face = "bold", colour = "#111111", hjust = 0),
    plot.subtitle    = element_text(size = 11.5, colour = "#444444", hjust = 0, margin = margin(b = 10)),
    plot.caption     = element_text(size = 10.2, colour = "#555555", hjust = 0, margin = margin(t = 10)),
    axis.title.y     = element_text(size = 16, colour = "#111111"),
    axis.text.x      = element_text(size = 11.3, angle = 42, hjust = 1, colour = "#222222"),
    axis.text.y      = element_text(size = 12, colour = "#222222"),
    axis.line        = element_line(linewidth = 0.7, colour = "#222222"),
    axis.ticks       = element_line(linewidth = 0.6, colour = "#222222"),
    panel.grid.major.y = element_line(colour = "#D9D9D9", linewidth = 0.5),
    panel.grid.minor = element_blank(),
    legend.position  = "right",
    legend.title     = element_text(size = 13, face = "bold"),
    legend.text      = element_text(size = 11),
    legend.key.height = unit(1.7, "cm"),
    plot.margin      = margin(14, 18, 12, 20)
  ) +
  guides(
    fill = guide_colorbar(
      frame.colour = "#444444",
      ticks.colour = "#444444",
      barwidth     = unit(0.65, "cm"),
      barheight    = unit(4.6, "cm")
    )
  ) +
  coord_cartesian(clip = "off")

## -------------------- Step 7.8 | Save Nature-Style Plot --------------------
ggsave(
  file.path(PATH_FIGURE, "MM_phewas_nature_style_model3.png"),
  p_nature, width = 14.2, height = 7.6, dpi = 400, bg = "white"
)
ggsave(
  file.path(PATH_FIGURE, "MM_phewas_nature_style_model3.pdf"),
  p_nature, width = 14.2, height = 7.6, dpi = 400, bg = "white"
)
cat("[OK] Saved: MM_phewas_nature_style_model3.png / .pdf ->", PATH_FIGURE, "\n")


# ==================== Step 8 | Done ====================

cat("\n===== All figures saved to:", PATH_FIGURE, "=====\n")
cat("  Figure 1: MM_biomarker_scan_main_model3.png\n")
cat("  Figure 2: MM_biomarker_scan_facet_model3.png\n")
cat("  Figure 3: MM_biomarker_forest_top_model3.png\n")
cat("  Figure 4: MM_phewas_nature_style_model3.png / .pdf\n")
