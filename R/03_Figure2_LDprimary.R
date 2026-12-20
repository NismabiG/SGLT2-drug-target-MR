###############################################################################
#  Step 3: Figure 2 with the LD-corrected IVW as the PRIMARY method
#
#  Redraws Figure 2 (main forest plot) from the saved results object, so the
#  main script does NOT need to be re-run (no OpenGWAS calls, no token needed).
#
#  What changes compared with the old Figure 2:
#    - "IVW, LD-corrected (primary)" is listed first and drawn on top of each
#      outcome, with a larger filled marker
#    - the old "IVW (random effects)" is relabelled "IVW, conventional"
#    - the other estimators are the sensitivity analyses
#    - A = binary outcomes (odds ratio, log scale), B = blood pressure (SD)
#
#  Run from the repository root:  Rscript R/03_Figure2_LDprimary.R
#  Output:    SGLT2_MR_reanalysis/figures/Figure2_MR_forest_LDprimary.(pdf|png|tiff)
###############################################################################

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })

OUT <- "SGLT2_MR_reanalysis"

## --- 1. estimates from the saved results ------------------------------------
build_tab <- function(RES) {
  rbindlist(lapply(RES, function(r) {
    cfg <- r$cfg
    m <- rbindlist(list(
      if (!is.null(r$mr))    r$mr[, .(method, nsnp, b, se, pval)],
      if (!is.null(r$ld))    r$ld[, .(method, nsnp, b, se, pval)],
      if (!is.null(r$clump)) r$clump[, .(method, nsnp, b, se, pval)]), fill = TRUE)
    m[, `:=`(key = cfg$key, trait = cfg$trait, source = cfg$source, type = cfg$type)]
    m
  }), fill = TRUE)
}

## Methods shown, in display order (top to bottom). Left: label in the data;
## right: label printed in the figure.
METHODS <- c("IVW (LD-corrected)"        = "IVW, LD-corrected (primary)",
             "IVW (clumped r2<0.1)"      = "IVW, clumped (r\u00b2 < 0.1)",
             "Inverse variance weighted" = "IVW, conventional",
             "Weighted median"           = "Weighted median",
             "Weighted mode"             = "Weighted mode",
             "MR Egger"                  = "MR-Egger")
COLS   <- c("#4a3aa7", "#1baf7a", "#2a78d6", "#eb6834", "#eda100", "#e87ba4")   # palette of the main script
SHAPES <- c(15, 18, 16, 17, 4, 25)
names(COLS) <- names(SHAPES) <- unname(METHODS)

## Outcome rows, top to bottom, with the label printed on the y axis
ROWS <- c(htn_ukb = "Hypertension\nUK Biobank", htn_fg = "Hypertension\nFinnGen R5",
          t2d_fg = "Type 2 diabetes\nFinnGen R5 (positive control)",
          sbp_ukb = "Systolic BP\nUK Biobank", dbp_ukb = "Diastolic BP\nUK Biobank")

prepare <- function(tab) {
  tab <- copy(tab)
  tab[, method := gsub("&lt;", "<", method, fixed = TRUE)]
  tab[method == "IVW (random effects)", method := "Inverse variance weighted"]   # either spelling
  tab[method == "MR-Egger", method := "MR Egger"]
  d <- tab[method %in% names(METHODS) & key %in% names(ROWS)]
  d[, lo_b := b - qnorm(0.975) * se][, hi_b := b + qnorm(0.975) * se]
  d[, `:=`(est = fifelse(type == "binary", exp(b), b),
           lo  = fifelse(type == "binary", exp(lo_b), lo_b),
           hi  = fifelse(type == "binary", exp(hi_b), hi_b))]
  d[, lab := factor(METHODS[method], levels = unname(METHODS))]
  d[, primary := method == "IVW (LD-corrected)"]
  d
}

forest_panel <- function(d, binary, title) {
  rows <- intersect(names(ROWS), unique(d$key)); n_m <- length(METHODS)
  # row 1 at the top; within a row the primary estimate is the highest point
  d[, y := (length(rows) - match(key, rows) + 1) + ((n_m + 1) / 2 - as.integer(lab)) * (0.8 / n_m)]
  ggplot(d, aes(x = est, y = y, colour = lab, shape = lab)) +
    geom_vline(xintercept = if (binary) 1 else 0, linetype = 2, linewidth = 0.3, colour = "grey40") +
    geom_errorbar(aes(xmin = lo, xmax = hi, linewidth = primary), width = 0, orientation = "y") +
    geom_point(aes(size = primary), fill = "white") +
    scale_linewidth_manual(values = c(`FALSE` = 0.4, `TRUE` = 0.8), guide = "none") +
    scale_size_manual(values = c(`FALSE` = 1.7, `TRUE` = 2.6), guide = "none") +
    scale_y_continuous(breaks = rev(seq_along(rows)), labels = unname(ROWS[rows]), expand = expansion(add = 0.5)) +
    scale_colour_manual(values = COLS, drop = FALSE, name = NULL) +
    scale_shape_manual(values = SHAPES, drop = FALSE, name = NULL) +
    labs(x = if (binary) "Odds ratio (95% CI)\nper 1-SD lower HbA1c" else "SD change (95% CI)\nper 1-SD lower HbA1c",
         y = NULL, title = title) +
    theme_classic(base_size = 9, base_family = "sans") +
    theme(axis.text = element_text(colour = "grey15"), axis.line = element_line(linewidth = 0.3),
          axis.ticks = element_line(linewidth = 0.3), legend.position = "bottom",
          panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.25),
          plot.title = element_text(size = 9, hjust = 0), plot.tag = element_text(face = "bold")) +
    guides(colour = guide_legend(nrow = 2, byrow = TRUE), shape = guide_legend(nrow = 2, byrow = TRUE)) +
    (if (binary) scale_x_log10() else NULL)
}

make_figure2 <- function(tab) {
  d <- prepare(tab)
  (forest_panel(d[type == "binary"], TRUE, "Hypertension and type 2 diabetes") +
   forest_panel(d[type != "binary"], FALSE, "Blood pressure")) +
    plot_layout(guides = "collect", ncol = 2) + plot_annotation(tag_levels = "A") &
    theme(legend.position = "bottom")
}

## --- 2. run ------------------------------------------------------------------
if (sys.nframe() == 0L || interactive()) {
  RES <- readRDS(file.path(OUT, "intermediate", "mr_results_all.rds"))
  tab <- build_tab(RES)
  cat("Primary (LD-corrected) estimates drawn:\n")
  print(prepare(tab)[primary == TRUE, .(key, nsnp, est = round(est, 3), lo = round(lo, 3), hi = round(hi, 3), pval = signif(pval, 2))])
  fig <- make_figure2(tab)
  base <- file.path(OUT, "figures", "Figure2_MR_forest_LDprimary")
  dir.create(dirname(base), recursive = TRUE, showWarnings = FALSE)
  ggsave(paste0(base, ".pdf"),  fig, width = 183, height = 120, units = "mm", device = grDevices::pdf, useDingbats = FALSE)
  ggsave(paste0(base, ".png"),  fig, width = 183, height = 120, units = "mm", dpi = 600, bg = "white")
  ggsave(paste0(base, ".tiff"), fig, width = 183, height = 120, units = "mm", dpi = 600, compression = "lzw", bg = "white")
  cat("Saved:", paste0(base, c(".pdf", ".png", ".tiff")), sep = "\n  ")
}

