###############################################################################
#  04_main_figures.R
#
#  Main Figures 2-6 and Additional file 1 Figure S5 of the manuscript.
#  Figure 1 (study design) was drawn in BioRender and is not made here.
#
#  Reads only saved results - no API calls, no OpenGWAS token needed:
#    SGLT2_MR_reanalysis/intermediate/mr_results_all.rds
#    SGLT2_MR_reanalysis/intermediate/coloc_regional_sumstats.rds
#    SGLT2_MR_reanalysis/tables/Supplementary_Tables_SGLT2_MR.xlsx   (Tables S11, S13)
#    SGLT2_MR_reanalysis/tables/Supplementary_Table_S20/S21/S23/S24/S25/S26.csv
#
#  Run from:  the repository root, after R/01_main_analysis.R
#  Output:    SGLT2_MR_reanalysis/figures_GenomeMedicine/
#             each figure as a separate PDF (vector), TIFF (600 dpi, LZW) and PNG (600 dpi)
###############################################################################

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork); library(openxlsx); library(scales)
})

OUT     <- Sys.getenv("SGLT2_OUT", "SGLT2_MR_reanalysis")
FIG_DIR <- Sys.getenv("SGLT2_FIG_DIR", file.path(OUT, "figures_GenomeMedicine"))
if (!dir.exists(OUT)) stop("Folder '", OUT, "' not found - set the working directory to article_4_sglt2.")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
FORMATS <- strsplit(Sys.getenv("SGLT2_FORMATS", "pdf,tiff,png"), ",")[[1]]

W_FULL <- 170                                  # mm, BMC double-column width
GENE_START <- 31494323; GENE_END <- 31502181   # SLC5A2, GRCh37 (as in the main script)
QC_EXCLUDED <- "rs8050500"                     # excluded from colocalization (Methods)

PAL <- c(blue = "#2a78d6", orange = "#eb6834", aqua = "#1baf7a", yellow = "#eda100",
         magenta = "#e87ba4", violet = "#4a3aa7", red = "#e34948", grey = "#8c8c8c")

theme_pub <- function(base = 8) {
  theme_classic(base_size = base, base_family = "sans") +
    theme(axis.text = element_text(colour = "grey15", size = base - 1),
          axis.title = element_text(size = base),
          axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
          strip.background = element_blank(), strip.text = element_text(face = "bold", hjust = 0, size = base),
          legend.position = "bottom", legend.text = element_text(size = base - 1),
          legend.key.size = unit(9, "pt"),
          panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.25),
          plot.title = element_text(size = base, hjust = 0), plot.tag = element_text(face = "bold", size = base + 2))
}

save_fig <- function(p, name, w, h) {          # w, h in mm
  base <- file.path(FIG_DIR, name)
  if ("pdf"  %in% FORMATS) ggsave(paste0(base, ".pdf"),  p, width = w, height = h, units = "mm", device = grDevices::cairo_pdf)
  if ("tiff" %in% FORMATS) ggsave(paste0(base, ".tiff"), p, width = w, height = h, units = "mm", dpi = 600, compression = "lzw", bg = "white")
  if ("png"  %in% FORMATS) ggsave(paste0(base, ".png"),  p, width = w, height = h, units = "mm", dpi = 600, bg = "white")
  cat("  saved", name, "\n")
}

z975 <- qnorm(0.975)

## ---------------------------------------------------------------------------
## 0. Data
## ---------------------------------------------------------------------------
RES <- readRDS(file.path(OUT, "intermediate", "mr_results_all.rds"))
REG <- readRDS(file.path(OUT, "intermediate", "coloc_regional_sumstats.rds"))
XLS <- file.path(OUT, "tables", "Supplementary_Tables_SGLT2_MR.xlsx")
tcsv <- function(s) fread(file.path(OUT, "tables", sprintf("Supplementary_Table_%s.csv", s)))
read_s <- function(sheet) {                    # sheets have a title row, then the header
  d <- as.data.table(read.xlsx(XLS, sheet = sheet, startRow = 2))
  num <- grep("^PP\\.|nsnps|max_PP|PP\\.H3_at_max", names(d), value = TRUE)
  for (v in num) set(d, j = v, value = suppressWarnings(as.numeric(d[[v]])))
  d
}

OUTCOMES <- c(htn_ukb = "Hypertension\nUK Biobank", htn_fg = "Hypertension\nFinnGen R5",
              t2d_fg = "Type 2 diabetes\nFinnGen R5", sbp_ukb = "Systolic BP\nUK Biobank",
              dbp_ukb = "Diastolic BP\nUK Biobank")
BINARY <- c("htn_ukb", "htn_fg", "t2d_fg")

mr_tab <- rbindlist(lapply(RES, function(r) {
  m <- rbindlist(list(r$mr[, .(method, nsnp, b, se, pval)],
                      if (!is.null(r$ld))    r$ld[, .(method, nsnp, b, se, pval)],
                      if (!is.null(r$clump)) r$clump[, .(method, nsnp, b, se, pval)]), fill = TRUE)
  m[, key := r$cfg$key]
}))
mr_tab[, method := gsub("&lt;", "<", method, fixed = TRUE)]
mr_tab[, `:=`(lo = b - z975 * se, hi = b + z975 * se)]
mr_tab[key %in% BINARY, `:=`(est = exp(b), lo = exp(lo), hi = exp(hi))]
mr_tab[!key %in% BINARY, est := b]

## ---------------------------------------------------------------------------
## Forest-plot helper (Figures 2 and S5)
## ---------------------------------------------------------------------------
forest <- function(d, methods, cols, shapes, binary, title) {
  rows <- intersect(names(OUTCOMES), unique(d$key)); nm <- length(methods)
  d <- d[method %in% names(methods) & key %in% rows]
  d[, lab := factor(methods[method], levels = unname(methods))]
  d[, y := (length(rows) - match(key, rows) + 1) + ((nm + 1) / 2 - as.integer(lab)) * (0.8 / nm)]
  d[, primary := method == "IVW (LD-corrected)"]
  ggplot(d, aes(est, y, colour = lab, shape = lab)) +
    geom_vline(xintercept = if (binary) 1 else 0, linetype = 2, linewidth = 0.3, colour = "grey40") +
    geom_errorbar(aes(xmin = lo, xmax = hi, linewidth = primary), width = 0, orientation = "y") +
    geom_point(aes(size = primary), fill = "white") +
    scale_linewidth_manual(values = c(`FALSE` = 0.4, `TRUE` = 0.8), guide = "none") +
    scale_size_manual(values = c(`FALSE` = 1.6, `TRUE` = 2.4), guide = "none") +
    scale_y_continuous(breaks = rev(seq_along(rows)), labels = unname(OUTCOMES[rows]), expand = expansion(add = 0.5)) +
    scale_colour_manual(values = cols, drop = FALSE, name = NULL) +
    scale_shape_manual(values = shapes, drop = FALSE, name = NULL) +
    labs(x = if (binary) "Odds ratio (95% CI)\nper 1-SD lower HbA1c" else "SD change (95% CI)\nper 1-SD lower HbA1c",
         y = NULL, title = title) +
    (if (binary) scale_x_log10() else NULL) + theme_pub()
}
two_panel <- function(methods, cols, shapes, ncol_leg) {
  names(cols) <- names(shapes) <- unname(methods)
  (forest(mr_tab[key %in% BINARY], methods, cols, shapes, TRUE, "Hypertension and type 2 diabetes") +
   forest(mr_tab[!key %in% BINARY], methods, cols, shapes, FALSE, "Blood pressure")) +
    plot_layout(guides = "collect") + plot_annotation(tag_levels = "A") &
    theme(legend.position = "bottom") &
    guides(colour = guide_legend(ncol = ncol_leg, byrow = TRUE), shape = guide_legend(ncol = ncol_leg, byrow = TRUE))
}

## ---------------------------------------------------------------------------
## Figure 2: three principal estimators
## ---------------------------------------------------------------------------
cat("Figure 2\n")
M2 <- c("IVW (LD-corrected)"      = "IVW, LD-adjusted (primary)",
        "MR-Egger (LD-corrected)" = "MR-Egger, LD-adjusted",
        "IVW (clumped r2<0.1)"    = "IVW, clumped (r\u00b2 < 0.1)")
fig2 <- two_panel(M2, c(PAL[["violet"]], PAL[["magenta"]], PAL[["aqua"]]), c(15, 25, 18), 3)
save_fig(fig2, "Figure2_MR_three_estimators", W_FULL, 105)

## ---------------------------------------------------------------------------
## Figure S5: all estimators (the full original Figure 2)
## ---------------------------------------------------------------------------
cat("Figure S5\n")
MS5 <- c(M2, "Inverse variance weighted" = "IVW, conventional", "MR Egger" = "MR-Egger, conventional",
         "Weighted median" = "Weighted median", "Weighted mode" = "Weighted mode")
figS5 <- two_panel(MS5, c(PAL[["violet"]], PAL[["magenta"]], PAL[["aqua"]], PAL[["blue"]], "#b05a8a", PAL[["orange"]], PAL[["yellow"]]),
                   c(15, 25, 18, 16, 6, 17, 4), 4)
save_fig(figS5, "FigureS5_MR_all_estimators", W_FULL, 130)

## ---------------------------------------------------------------------------
## Figure 3: regional association (A) and colocalization +/-100 kb (B), +/-500 kb (C)
## ---------------------------------------------------------------------------
cat("Figure 3\n")
INSTR <- unique(unlist(lapply(RES, function(r) r$dat$SNP)))
REG_LAB <- c(hba1c = "HbA1c (UK Biobank)", eqtl = "SLC5A2 expression, blood (eQTLGen)",

             sbp_ukb = "Systolic BP (UK Biobank)", dbp_ukb = "Diastolic BP (UK Biobank)")
rp <- rbindlist(lapply(names(REG_LAB), function(k) REG[[k]][, .(pos = position, logp = -log10(p), rsid, trait = REG_LAB[[k]])]))
rp <- rp[pos >= GENE_START - 1e5 & pos <= GENE_END + 1e5 & rsid != QC_EXCLUDED & is.finite(logp)]
rp[, `:=`(pos = pos / 1e6, trait = factor(trait, levels = REG_LAB), instrument = rsid %in% INSTR)]
lead <- rp[, .SD[which.max(logp)], by = trait]
KEY3 <- c("Other variant", "MR instrument", "Lead variant in window", "SLC5A2 gene", "P = 5 \u00d7 10\u207b\u2078")
rp[, cls := factor(ifelse(instrument, "MR instrument", "Other variant"), levels = KEY3[1:3])]
lead[, cls := factor("Lead variant in window", levels = KEY3[1:3])]
fig3a <- ggplot(rp, aes(pos, logp)) +
  geom_rect(data = data.frame(k = "SLC5A2 gene"), aes(xmin = GENE_START / 1e6, xmax = GENE_END / 1e6, ymin = -Inf, ymax = Inf, fill = k),
            inherit.aes = FALSE, alpha = 0.18) +
  geom_hline(data = data.frame(k = KEY3[5]), aes(yintercept = -log10(5e-8), linetype = k), linewidth = 0.3, colour = "grey30") +
  geom_point(data = rp[cls == "Other variant"], aes(colour = cls, shape = cls, size = cls)) +
  geom_point(data = rp[cls == "MR instrument"], aes(colour = cls, shape = cls, size = cls)) +
  geom_point(data = lead, aes(colour = cls, shape = cls, size = cls), fill = PAL[["yellow"]], stroke = 0.3) +
  geom_text(data = lead, aes(label = rsid, hjust = ifelse(pos < mean(range(rp$pos)), -0.15, 1.15)), size = 2.4, vjust = -0.6) +
  scale_colour_manual(values = setNames(c("grey65", PAL[["red"]], "black"), KEY3[1:3]), name = NULL, drop = FALSE) +
  scale_shape_manual(values = setNames(c(16, 16, 23), KEY3[1:3]), name = NULL, drop = FALSE) +
  scale_size_manual(values = setNames(c(0.5, 1.3, 2.4), KEY3[1:3]), name = NULL, drop = FALSE) +
  scale_fill_manual(values = setNames(PAL[["blue"]], "SLC5A2 gene"), name = NULL,
                    labels = expression(italic(SLC5A2)~gene)) +
  scale_linetype_manual(values = setNames(3, KEY3[5]), name = NULL) +
  guides(colour = guide_legend(order = 1, override.aes = list(size = c(1.5, 2, 2.4), fill = c(NA, NA, PAL[["yellow"]]))),
         shape = guide_legend(order = 1), size = guide_legend(order = 1),
         fill = guide_legend(order = 2, override.aes = list(alpha = 0.3)), linetype = guide_legend(order = 3)) +
  facet_wrap(~trait, ncol = 2, scales = "free_y") +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.25))) +
  scale_x_continuous(breaks = seq(31.40, 31.60, 0.05)) +
  labs(x = "Chromosome 16 position (Mb, GRCh37)", y = expression(-log[10](italic(P)))) + theme_pub() +
  theme(legend.position = "bottom", legend.box = "horizontal", legend.margin = margin(0, 0, 0, 0))

S11 <- read_s("Table_S11")
short <- function(x) {
  x <- gsub("SLC5A2 expression \\(eQTLGen\\)", "SLC5A2 expression (blood)", x)
  x <- gsub("Hypertension", "HTN", x); x
}
S11[, pair := paste(short(trait1), "vs", short(trait2))]
pair_levels <- rev(unique(S11$pair))
hc <- melt(S11, id.vars = c("window", "pair"), measure.vars = paste0("PP.H", 0:4), variable.name = "H", value.name = "PP")
hc[, `:=`(pair = factor(pair, levels = pair_levels),
          H = factor(H, levels = paste0("PP.H", 0:4),
                     labels = c("H0: no signal", "H1: trait 1 only", "H2: trait 2 only", "H3: distinct variants", "H4: shared variant")))]
hcols <- c("H0: no signal" = "#d9d9d9", "H1: trait 1 only" = PAL[["aqua"]], "H2: trait 2 only" = PAL[["yellow"]],
           "H3: distinct variants" = PAL[["orange"]], "H4: shared variant" = PAL[["blue"]])
coloc_panel <- function(w, ttl, ylab = TRUE) {
  ggplot(hc[window == w], aes(PP, pair, fill = H)) + geom_col(width = 0.7, colour = "white", linewidth = 0.2) +
    scale_fill_manual(values = hcols, name = NULL, drop = FALSE) +
    scale_x_continuous(expand = c(0, 0), breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    labs(x = "Posterior probability (coloc.abf)", y = NULL, title = ttl) + theme_pub() +
    (if (!ylab) theme(axis.text.y = element_blank()) else NULL)
}
fig3bc <- (coloc_panel("+/-100 kb", "\u00b1100 kb window") | coloc_panel("+/-500 kb", "\u00b1500 kb window", ylab = FALSE)) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom", plot.margin = margin(5, 10, 5, 5)) &
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))
fig3 <- wrap_plots(wrap_elements(full = fig3a + labs(tag = "A")),
                   wrap_elements(full = fig3bc + plot_annotation(tag_levels = list(c("B", "C")))),
                   ncol = 1, heights = c(1.1, 0.9))
save_fig(fig3, "Figure3_regional_colocalization", W_FULL, 170)

## ---------------------------------------------------------------------------
## Figure 4: HbA1c-anchored vs expression-anchored proxies
## ---------------------------------------------------------------------------
cat("Figure 4\n")
S20 <- tcsv("S20"); S25 <- tcsv("S25")
hb <- mr_tab[method == "IVW (LD-corrected)", .(key, b, se)]
hb[, proxy := "HbA1c-anchored (per 1-SD lower HbA1c)"]
ex <- S20[instrument_set == "Lead cis-eQTL (SMR)", .(key = sub("^hba1c_out$", "hba1c", outcome_key), b, se)]
ex[, proxy := "Expression-anchored (per 1-SD lower blood SLC5A2)"]
glu <- S25[trait_key == "glucose" & method == "IVW (LD-corrected)", .(key = "glucose", b, se)]
glu[, proxy := "HbA1c-anchored (per 1-SD lower HbA1c)"]
p4 <- rbindlist(list(hb, ex, glu))
p4[, `:=`(lo = b - z975 * se, hi = b + z975 * se)]
p4[key %in% BINARY, `:=`(est = exp(b), lo = exp(lo), hi = exp(hi))]
p4[!key %in% BINARY, est := b]
LAB4 <- c(OUTCOMES, glucose = "Random glucose\nUK Biobank", hba1c = "HbA1c\nUK Biobank")
PROXY_COL <- c("HbA1c-anchored (per 1-SD lower HbA1c)" = PAL[["violet"]], "Expression-anchored (per 1-SD lower blood SLC5A2)" = PAL[["orange"]])
# Shade only established treatment-induced changes (BP and glycemia),
# not disease outcomes (hypertension, type 2 diabetes).
SHADE_LAB <- "Direction of established treatment-induced\nchange (lower BP and glycemia)"
PROXY_SHP <- c("HbA1c-anchored (per 1-SD lower HbA1c)" = 15, "Expression-anchored (per 1-SD lower blood SLC5A2)" = 16)
cmp_panel <- function(keys, binary, xlab, title, shade = TRUE) {
  d <- p4[key %in% keys]; d[, row := length(keys) - match(key, keys) + 1]
  d[, y := row + ifelse(grepl("^HbA1c", proxy), 0.15, -0.15)]
  null <- if (binary) 1 else 0
  ggplot(d, aes(est, y, colour = proxy, shape = proxy)) +
    (if (shade) geom_rect(data = data.frame(k = SHADE_LAB),
              aes(xmin = if (binary) 0 else -Inf, xmax = null, ymin = -Inf, ymax = Inf, fill = k), inherit.aes = FALSE, alpha = 0.12) else NULL) +
    scale_fill_manual(values = setNames(PAL[["aqua"]], SHADE_LAB), name = NULL, drop = FALSE) +
    geom_vline(xintercept = null, linetype = 2, linewidth = 0.3, colour = "grey40") +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, orientation = "y", linewidth = 0.6) +
    geom_point(size = 2.2) +
    scale_y_continuous(breaks = rev(seq_along(keys)), labels = unname(LAB4[keys]), expand = expansion(add = 0.6)) +
    scale_colour_manual(values = PROXY_COL, name = NULL, labels = function(x) sub(" \\(", "\n(", x)) +
    scale_shape_manual(values = PROXY_SHP, name = NULL, labels = function(x) sub(" \\(", "\n(", x)) +
    labs(x = xlab, y = NULL, title = title) + (if (binary) scale_x_log10() else NULL) + theme_pub()
}
f4a <- cmp_panel(c("sbp_ukb", "dbp_ukb"), FALSE, "SD change (95% CI)", "Blood pressure")
f4b <- cmp_panel(c("htn_ukb", "htn_fg", "t2d_fg"), TRUE, "Odds ratio (95% CI)", "Hypertension and type 2 diabetes", shade = FALSE)
f4c <- cmp_panel(c("glucose", "hba1c"), FALSE, "SD change (95% CI)", "Glycemic traits")
fig4 <- (f4a + f4b + f4c + guide_area()) +
  plot_layout(design = "AB\nCB\nCD", heights = c(2, 0.6, 1.6), guides = "collect") + plot_annotation(tag_levels = "A") &
  guides(colour = guide_legend(ncol = 1, order = 1), shape = guide_legend(ncol = 1, order = 1), fill = guide_legend(order = 2)) &
  theme(legend.key.spacing.y = unit(3, "pt"), legend.justification = "left")
save_fig(fig4, "Figure4_proxy_comparison", W_FULL, 115)

## ---------------------------------------------------------------------------
## Figure 5: glycemic and erythrocytic profiles (A) and variant-level heatmap (B)
## ---------------------------------------------------------------------------
cat("Figure 5\n")
RBC_ORDER <- c(glucose = "Random glucose", hgb = "Hemoglobin", rbc = "Red cell count", hct = "Hematocrit",
               mcv = "Mean corpuscular volume", mch = "Mean corpuscular hemoglobin",
               rdw = "Red cell distribution width", retic = "Reticulocyte count")
f5 <- S25[method == "IVW (LD-corrected)"]
missing_keys <- setdiff(names(RBC_ORDER), f5$trait_key)
if (length(missing_keys)) stop("Table S25 trait keys not found: ", paste(missing_keys, collapse = ", "),
                               " - check unique(S25$trait_key) and edit RBC_ORDER.")
f5 <- f5[trait_key %in% names(RBC_ORDER)]
f5[, `:=`(lab = factor(RBC_ORDER[trait_key], levels = rev(RBC_ORDER)),
          group = ifelse(trait_key == "glucose", "Glycemic", "Erythrocytic"))]
fig5a <- ggplot(f5, aes(b, lab, colour = group)) +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3, colour = "grey40") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, orientation = "y", linewidth = 0.6) +
  geom_point(size = 2.2, shape = 15) +
  scale_colour_manual(values = c(Glycemic = PAL[["aqua"]], Erythrocytic = PAL[["red"]]), name = NULL) +
  labs(x = "SD change (95% CI) per 1-SD lower HbA1c\nIVW, LD-adjusted (13 variants)", y = NULL) + theme_pub()

S26 <- tcsv("S26")
z <- melt(S26, id.vars = "SNP", variable.name = "trait", value.name = "z")
z[, trait := as.character(trait)]
US <- c("Haemoglobin concentration" = "Hemoglobin concentration", "Haematocrit" = "Hematocrit",
        "Mean corpuscular haemoglobin" = "Mean corpuscular hemoglobin", "HbA1c (lower)" = "HbA1c (lowering)")
for (k in names(US)) { z[trait == k, trait := US[[k]]]; setnames(S26, k, US[[k]], skip_absent = TRUE) }
z[, `:=`(zc = pmax(pmin(z, 6), -6), sig = abs(z) > qnorm(0.975))]
z[, trait := factor(trait, levels = setdiff(names(S26), "SNP"))]
snp_order <- S26[order(-`HbA1c (lowering)`), SNP]
z[, SNP := factor(SNP, levels = rev(snp_order))]
fig5b <- ggplot(z, aes(trait, SNP, fill = zc)) + geom_tile(colour = "white", linewidth = 0.3) +
  geom_point(data = z[sig == TRUE], size = 0.6, colour = "black") +
  scale_fill_gradient2(low = PAL[["blue"]], mid = "white", high = PAL[["red"]], midpoint = 0, limits = c(-6, 6),
                       breaks = c(-6, -3, 0, 3, 6), labels = c("\u2264 \u22126", "\u22123", "0", "3", "\u2265 6"),
                       name = "z-score (HbA1c-\nlowering allele)") +
  labs(x = NULL, y = NULL) + theme_pub() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1), axis.line = element_blank(), axis.ticks = element_blank(),
        legend.position = "right", panel.grid.major.x = element_blank())
fig5 <- (fig5a / fig5b) + plot_layout(heights = c(1, 2.2)) + plot_annotation(tag_levels = "A")
save_fig(fig5, "Figure5_glycemic_erythrocytic", W_FULL, 170)

## ---------------------------------------------------------------------------
## Figure 6: tissue-specific eQTL direction (A), neighboring-gene eQTLs (B), colocalization (C)
## ---------------------------------------------------------------------------
cat("Figure 6\n")
S21 <- tcsv("S21")
k <- S21[SNP %in% INSTR & tissue %in% c("Kidney_Cortex", "Whole_Blood")]
k[, tissue := factor(ifelse(tissue == "Kidney_Cortex", "Kidney cortex (GTEx v8)", "Whole blood (GTEx v8)"),
                     levels = c("Kidney cortex (GTEx v8)", "Whole blood (GTEx v8)"))]
cnt <- k[, .(n = .N, lower = sum(nes_HbA1c_lowering_allele < 0), lower_sig = sum(nes_HbA1c_lowering_allele < 0 & pval < 0.05)), by = tissue]
cnt[, lab := sprintf("%d of %d lower (%d at P < 0.05)", lower, n, lower_sig)]
print(cnt)
k[, SNP := factor(SNP, levels = k[tissue == "Kidney cortex (GTEx v8)"][order(nes_HbA1c_lowering_allele), SNP])]
k[, sig := ifelse(pval < 0.05, "P < 0.05", "P \u2265 0.05")]
fig6a <- ggplot(k, aes(nes_HbA1c_lowering_allele, SNP, fill = sig)) +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3, colour = "grey40") +
  geom_point(shape = 21, size = 2, colour = "grey20", stroke = 0.3) +
  facet_wrap(~tissue, nrow = 1, labeller = labeller(tissue = setNames(paste0(cnt$tissue, "\n", cnt$lab), cnt$tissue))) +
  scale_fill_manual(values = c("P < 0.05" = PAL[["violet"]], "P \u2265 0.05" = "white"), name = NULL) +
  labs(x = "SLC5A2 eQTL effect (NES) of the HbA1c-lowering allele", y = NULL) + theme_pub()

S23 <- tcsv("S23"); S24 <- tcsv("S24")
tested <- S24[!is.na(sbp_ukb), symbol]
n <- S23[symbol %in% tested]
n[, col := ifelse(ref_type == "HbA1c-lowering allele", SNP, paste0(SNP, "\n(blood eQTL lead)"))]
n[, slp := pmin(-log10(p), 50) * sign(beta_aligned)]
col_levels <- c(sort(unique(n[ref_type == "HbA1c-lowering allele", col])), unique(n[ref_type != "HbA1c-lowering allele", col]))
gene_levels <- n[, .(m = max(-log10(p))), by = symbol][order(m), symbol]
n[, `:=`(col = factor(col, levels = col_levels), symbol = factor(symbol, levels = gene_levels))]
fig6b <- ggplot(n, aes(col, symbol, fill = slp)) + geom_tile(colour = "white", linewidth = 0.3) +
  geom_point(data = n[p < 5e-8], size = 0.6, colour = "black") +
  scale_fill_gradient2(low = PAL[["blue"]], mid = "white", high = PAL[["red"]], midpoint = 0, limits = c(-50, 50),
                       breaks = c(-50, -25, 0, 25, 50), labels = c("\u2264 \u221250", "\u221225", "0", "25", "\u2265 50"),
                       name = expression(atop("Signed", -log[10](italic(P))))) +
  labs(x = NULL, y = NULL) + theme_pub() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 6), axis.line = element_blank(),
        axis.ticks = element_blank(), legend.position = "right", panel.grid.major.x = element_blank(),
        axis.text.y = element_text(face = "italic"))

COLOC_LAB <- c(eqtl = "SLC5A2 expr. (blood)", hba1c = "HbA1c", sbp_ukb = "SBP (UKB)",
               dbp_ukb = "DBP (UKB)", htn_ukb = "HTN (UKB)", htn_fg = "HTN (FinnGen)")
cc <- melt(S24[symbol %in% tested, c("symbol", names(COLOC_LAB)), with = FALSE], id.vars = "symbol", variable.name = "trait", value.name = "PP")
cc[, `:=`(trait = factor(COLOC_LAB[as.character(trait)], levels = COLOC_LAB),
          symbol = factor(symbol, levels = S24[symbol %in% tested][order(sbp_ukb), symbol]),
          lab = ifelse(is.na(PP), "", formatC(PP, format = "f", digits = 2)))]
fig6c <- ggplot(cc, aes(trait, symbol, fill = PP)) + geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = lab, colour = PP > 0.6), size = 1.9) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey15"), guide = "none") +
  scale_fill_gradient(low = "#f4f4f4", high = PAL[["blue"]], limits = c(0, 1), na.value = "white", name = "PP.H4") +
  labs(x = NULL, y = NULL) + theme_pub() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1), axis.line = element_blank(), axis.ticks = element_blank(),
        legend.position = "right", panel.grid.major.x = element_blank(), axis.text.y = element_text(face = "italic"))

fig6 <-wrap_plots(fig6a, wrap_plots(fig6b, fig6c, widths = c(1.7, 1)), ncol = 1, heights = c(1, 1.25)) +
  plot_annotation(tag_levels = "A")
save_fig(fig6, "Figure6_tissue_neighboring_genes", W_FULL, 170)

cat("\nAll figures written to", FIG_DIR, "\n")
