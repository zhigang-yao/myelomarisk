# ============================================================
# Part 2 | Table-style forest plot for targeted biomarkers
# Script type : Viz (visualization only)
# Input       : data_processed/phewas_results.rds
# Output      : Part_2_Figure/MM_target_biomarkers_forest.*
# Run AFTER   : Part2_Anal_PheWAS_Cox_MM.R
# Notes       :
#   - Actual Model 2 displayed as "Model 1"
#   - Actual Model 3 displayed as "Model 2"
#   - Category order: alphabetical, Others last
#   - Within-category order: alphabetical by display name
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
  library(tidyr)
  library(stringr)
  library(forestploter)
  library(grid)
  library(tibble)
})


# ==================== Step 1 | Load Data ====================

phewas_results <- readRDS(file.path(PATH_PROCESSED, "phewas_results.rds"))

cat("phewas_results loaded: N rows =", nrow(phewas_results), "\n\n")


# ==================== Step 2 | Define Target Biomarkers ====================

target_biomarkers <- list(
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
  "Inflammation" = c(
    "white_blood_cell_count",
    "neutrophil_count",
    "neutrophil_percentage",
    "lymphocyte_percentage",
    "monocyte_count",
    "eosinophil_count"
  ),
  "Kidney" = c(
    "cystatin_c"
  ),
  "Protein Metabolism" = c(
    "total_protein",
    "albumin",
    "albumin_globulin_ratio"
  ),
  "Others" = c(
    "corrected_calcium"
  )
)

# 大类顺序：字母序，Others 末位
system_levels_target <- names(target_biomarkers)

target_map <- tibble(
  system    = rep(names(target_biomarkers), lengths(target_biomarkers)),
  biomarker = unlist(target_biomarkers, use.names = FALSE)
)


# ==================== Step 3 | Helper Functions ====================

pretty_biomarker_name <- function(x) {
  x <- str_replace_all(x, "_", " ")
  x <- str_to_title(x)
  x <- str_replace_all(x, "\\bAlbumin Globulin Ratio\\b", "Albumin/Globulin Ratio")
  x <- str_replace_all(x, "\\bRed Blood Cell Width\\b",   "Red Blood Cell Width (RDW)")
  x
}


# ==================== Step 4 | Prepare Plot Data ====================

## -------------------- Step 4.1 | Filter & Label --------------------
plot_df <- phewas_results %>%
  filter(note == "Success", model %in% c("Model 2", "Model 3")) %>%
  select(-any_of("system")) %>%
  inner_join(target_map, by = "biomarker") %>%
  mutate(
    system          = factor(system, levels = system_levels_target),
    biomarker_label = pretty_biomarker_name(biomarker),
    model_display   = recode(model, `Model 2` = "Model 1", `Model 3` = "Model 2"),
    model_display   = factor(model_display, levels = c("Model 1", "Model 2")),
    HR_CI           = sprintf("%.2f (%.2f\u2013%.2f)", HR, CI_low, CI_high),
    fdr_text        = ifelse(
      is.na(p_fdr), "",
      ifelse(p_fdr < 0.001,
             formatC(p_fdr, format = "e", digits = 2),
             sprintf("%.3f", p_fdr))
    )
  )

## -------------------- Step 4.2 | Within-category order: alphabetical by pretty name --------------------
order_ref <- plot_df %>%
  filter(model_display == "Model 2") %>%
  group_by(system) %>%
  arrange(biomarker_label, .by_group = TRUE) %>%   # alphabetical within category
  mutate(order_in_system = row_number()) %>%
  ungroup() %>%
  select(system, biomarker, order_in_system)

plot_df <- plot_df %>%
  left_join(order_ref, by = c("system", "biomarker"))

## -------------------- Step 4.3 | Reshape to wide --------------------
wide_df <- plot_df %>%
  select(system, biomarker, biomarker_label, order_in_system,
         model_display, HR, CI_low, CI_high, HR_CI, fdr_text) %>%
  pivot_wider(
    names_from  = model_display,
    values_from = c(HR, CI_low, CI_high, HR_CI, fdr_text),
    names_sep   = "__"
  ) %>%
  arrange(system, order_in_system)


# ==================== Step 5 | Build Table Rows ====================
# Category headers + data rows; forest columns placed in positions 2 and 5

table_rows <- list()

for (sys in system_levels_target) {
  sub <- wide_df %>% filter(system == sys)
  if (nrow(sub) == 0) next

  header_row <- tibble(
    Characteristics = sys,
    Forest1 = "", HR_CI_1 = "", FDR_1 = "",
    Forest2 = "", HR_CI_2 = "", FDR_2 = "",
    is_header = TRUE,
    mean1 = NA_real_, lower1 = NA_real_, upper1 = NA_real_,
    mean2 = NA_real_, lower2 = NA_real_, upper2 = NA_real_
  )

  data_rows <- sub %>%
    transmute(
      Characteristics = paste0("  ", biomarker_label),
      Forest1 = strrep(" ", 24),
      HR_CI_1 = `HR_CI__Model 1`,
      FDR_1   = `fdr_text__Model 1`,
      Forest2 = strrep(" ", 24),
      HR_CI_2 = `HR_CI__Model 2`,
      FDR_2   = `fdr_text__Model 2`,
      is_header = FALSE,
      mean1  = `HR__Model 1`,
      lower1 = `CI_low__Model 1`,
      upper1 = `CI_high__Model 1`,
      mean2  = `HR__Model 2`,
      lower2 = `CI_low__Model 2`,
      upper2 = `CI_high__Model 2`
    )

  table_rows[[length(table_rows) + 1]] <- header_row
  table_rows[[length(table_rows) + 1]] <- data_rows
}

forest_table <- bind_rows(table_rows)

## -------------------- Step 5.1 | Add Model Header Row --------------------
model_header <- tibble(
  Characteristics = "",
  Forest1 = "", HR_CI_1 = "Model 1\nHR (95% CI)", FDR_1 = "Model 1\nFDR",
  Forest2 = "", HR_CI_2 = "Model 2\nHR (95% CI)", FDR_2 = "Model 2\nFDR",
  is_header = TRUE,
  mean1 = NA_real_, lower1 = NA_real_, upper1 = NA_real_,
  mean2 = NA_real_, lower2 = NA_real_, upper2 = NA_real_
)

plot_table <- bind_rows(model_header, forest_table)


# ==================== Step 6 | Forest Theme ====================

tm <- forest_theme(
  base_size    = 11,
  refline_col  = "#7F7F7F",
  refline_lty  = "dashed",
  ci_pch       = c(16, 16),
  ci_cex       = 1.3,
  ci_lwd       = 2.0,
  ci_col       = c("#F8766D", "#00BFC4"),
  ci_fill      = c("#F8766D", "#00BFC4"),
  ci_alpha     = 1,
  legend_name  = "Model (displayed)",
  legend_value = c("Model 1", "Model 2"),
  footnote_cex = 0.9,
  core   = list(fg_params  = list(hjust = 0, x = 0.02)),
  colhead = list(fg_params = list(fontface = "bold"))
)


# ==================== Step 7 | Build Forest Plot ====================

plot_table_show <- plot_table[, c(
  "Characteristics",
  "Forest1", "HR_CI_1", "FDR_1",
  "Forest2", "HR_CI_2", "FDR_2"
)]

# Blank column names (model labels are embedded in the first data row)
colnames(plot_table_show) <- rep("", 7)

p <- forest(
  plot_table_show,
  est       = list(plot_table$mean1,  plot_table$mean2),
  lower     = list(plot_table$lower1, plot_table$lower2),
  upper     = list(plot_table$upper1, plot_table$upper2),
  ci_column = c(2, 5),
  ref_line  = 1,
  xlim      = c(0.5, 1.5),
  ticks_at  = c(0.5, 1.0, 1.5),
  ticks_digits = c(2, 2),
  theme     = tm
)

## -------------------- Step 7.1 | Style Category Header Rows --------------------
header_rows <- which(plot_table$is_header)

for (r in header_rows) {
  p2 <- edit_plot(p, row = r, col = 1:7, which = "background",
                  gp = gpar(fill = "#EFEFEF", col = NA))
  if (!is.null(p2)) p <- p2

  p2 <- edit_plot(p, row = r, col = 1:7, which = "text",
                  gp = gpar(fontface = "bold"))
  if (!is.null(p2)) p <- p2
}

## -------------------- Step 7.2 | Top Border --------------------
p2 <- add_border(p, part = "body", row = 1, gp = gpar(lwd = 1))
if (!is.null(p2)) p <- p2

if (is.null(p)) stop("Forest object 'p' is NULL. Check forest() and edit_plot() steps.")


# ==================== Step 8 | Draw & Save ====================
# Draw helper: title viewport + forest viewport

draw_forest_page <- function() {
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(
    layout = grid::grid.layout(
      nrow = 2, ncol = 1,
      heights = grid::unit(c(0.08, 0.92), "npc")
    )
  ))

  # Title
  grid::pushViewport(grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
  grid::grid.text(
    "Target biomarker associations with incident multiple myeloma",
    x  = grid::unit(0.5, "npc"),
    y  = grid::unit(0.5, "npc"),
    gp = grid::gpar(fontsize = 22, fontface = "bold")
  )
  grid::upViewport()

  # Forest
  grid::pushViewport(grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
  grid::grid.draw(p)
  grid::upViewport(2)
}

## -------------------- Step 8.1 | Save PNG --------------------
png_path <- file.path(PATH_FIGURE, "MM_target_biomarkers_forest.png")
png(png_path, width = 3000, height = 1700, res = 220)
draw_forest_page()
dev.off()
cat("[OK] Saved:", png_path, "\n")

## -------------------- Step 8.2 | Save PDF --------------------
pdf_path <- file.path(PATH_FIGURE, "MM_target_biomarkers_forest.pdf")
pdf(pdf_path, width = 15, height = 8.5, useDingbats = FALSE)
draw_forest_page()
dev.off()
cat("[OK] Saved:", pdf_path, "\n")

cat("\n===== Part2_Viz_Forest_Targeted_MM done =====\n")
