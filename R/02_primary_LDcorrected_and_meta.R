###############################################################################
#  Step 2 (after R/01_main_analysis.R)
#  Re-centres the paper on the LD-corrected (correlated-instrument) IVW as the
#  PRIMARY method, and adds the fixed-effect meta-analysis of the UK Biobank and
#  FinnGen hypertension estimates on that scale.
#
#  Runs from the saved results object - no API calls, no re-run of the main
#  script. Takes a few seconds.
#
#  Run from the repository root:  Rscript R/02_primary_LDcorrected_and_meta.R
###############################################################################

library(data.table)

OUT       <- "SGLT2_MR_reanalysis"
ALPHA_BONF <- 0.05 / 3            # three primary outcomes
SBP_SD_MMHG <- 19.5
DBP_SD_MMHG <- 10.6

RES <- readRDS(file.path(OUT, "intermediate", "mr_results_all.rds"))

## --- pull every estimate, keyed by outcome -------------------------------
grab <- function(r) {
  cfg <- r$cfg
  m <- rbindlist(list(
    if (!is.null(r$mr))    r$mr[, .(method = method, nsnp, b, se, pval)],
    if (!is.null(r$ld))    r$ld[, .(method, nsnp, b, se, pval)],
    if (!is.null(r$clump)) r$clump[, .(method, nsnp, b, se, pval)]
  ), fill = TRUE)
  m[, `:=`(key = cfg$key, trait = cfg$trait, source = cfg$source, role = cfg$role,
           type = cfg$type, sd_raw = if (!is.null(cfg$sd_raw)) cfg$sd_raw else NA_real_)]
  m
}
tab <- rbindlist(lapply(RES, grab), fill = TRUE)
tab[, method := sub("^Inverse variance weighted$", "IVW (random effects)", method)]

## --- report helper: OR for binary, SD (+mmHg) for continuous --------------
fmt_p <- function(p) ifelse(p < 1e-3, sprintf("%.2e", p), sprintf("%.3f", p))
report <- function(x) {
  lo <- x$b - 1.959964 * x$se; hi <- x$b + 1.959964 * x$se
  if (x$type == "binary") {
    sprintf("OR %.3f (95%% CI %.3f-%.3f), P = %s, %d variants",
            exp(x$b), exp(lo), exp(hi), fmt_p(x$pval), x$nsnp)
  } else {
    sprintf("%.3f SD (95%% CI %.3f-%.3f), P = %s, %d variants; approx. %.1f mmHg (%.1f, %.1f)",
            x$b, lo, hi, fmt_p(x$pval), x$nsnp,
            x$b * x$sd_raw, lo * x$sd_raw, hi * x$sd_raw)
  }
}

## --- fixed-effect meta-analysis of hypertension, LD-corrected scale -------
meta_fe <- function(b, se) {
  w <- 1 / se^2
  bp <- sum(w * b) / sum(w); sep <- sqrt(1 / sum(w))
  Q  <- sum(w * (b - bp)^2); df <- length(b) - 1
  list(b = bp, se = sep, p = 2 * pnorm(abs(bp / sep), lower.tail = FALSE),
       Q = Q, Q_df = df, Q_p = pchisq(Q, df, lower.tail = FALSE),
       I2 = max(0, (Q - df) / Q) * 100, k = length(b))
}

pool_one <- function(meth) {
  d <- tab[key %in% c("htn_ukb", "htn_fg") & method == meth]
  if (nrow(d) != 2) return(NULL)
  m <- meta_fe(d$b, d$se)
  data.table(method = meth, k = m$k,
             OR = exp(m$b), lo = exp(m$b - 1.959964 * m$se), hi = exp(m$b + 1.959964 * m$se),
             P = m$p, Q = m$Q, Q_df = m$Q_df, Q_p = m$Q_p, I2 = m$I2)
}
pooled <- rbindlist(lapply(c("IVW (LD-corrected)", "IVW (random effects)",
                             "IVW (clumped r2<0.1)"), pool_one), fill = TRUE)

## --- print the block for the manuscript -----------------------------------
cat("\n==========================================================\n")
cat(" PRIMARY ANALYSIS: IVW (LD-corrected), correlated instruments\n")
cat("==========================================================\n")
for (k in c("t2d_fg", "htn_ukb", "sbp_ukb", "dbp_ukb", "htn_fg")) {
  x <- tab[key == k & method == "IVW (LD-corrected)"]
  if (!nrow(x)) next
  flag <- if (k %in% c("htn_ukb", "sbp_ukb", "dbp_ukb"))
    sprintf("  [Bonferroni P<%.4f: %s]", ALPHA_BONF,
            ifelse(x$pval < ALPHA_BONF, "PASS", "does not pass")) else ""
  cat(sprintf("%-22s %s%s\n", paste0(x$trait, " (", x$source, ")"), report(x), flag))
}

cat("\n--- MR-Egger (LD-corrected), same instrument set ---\n")
for (k in c("htn_ukb", "sbp_ukb", "dbp_ukb")) {
  x <- tab[key == k & method == "MR-Egger (LD-corrected)"]
  if (nrow(x)) cat(sprintf("%-22s %s\n", x$trait, report(x)))
}

cat("\n--- Sensitivity: independent instruments (clumped r2<0.1) ---\n")
for (k in c("t2d_fg", "htn_ukb", "sbp_ukb", "dbp_ukb", "htn_fg")) {
  x <- tab[key == k & method == "IVW (clumped r2<0.1)"]
  if (nrow(x)) cat(sprintf("%-22s %s\n", x$trait, report(x)))
}

cat("\n--- Sensitivity: conventional IVW (assumes independence, 14 variants) ---\n")
for (k in c("t2d_fg", "htn_ukb", "sbp_ukb", "dbp_ukb", "htn_fg")) {
  x <- tab[key == k & method == "IVW (random effects)"]
  if (nrow(x)) cat(sprintf("%-22s %s\n", x$trait, report(x)))
}

cat("\n--- Robust estimators (independent instruments only; a correlation\n")
cat("    matrix cannot be supplied to weighted median or mode) ---\n")
print(tab[key %in% c("t2d_fg", "htn_ukb", "sbp_ukb", "dbp_ukb") &
          method %in% c("Weighted median", "Weighted mode", "Simple mode"),
          .(trait, method, nsnp, b = round(b, 3), pval = signif(pval, 2))])

cat("\n==========================================================\n")
cat(" POOLED HYPERTENSION (UK Biobank + FinnGen, fixed effect)\n")
cat("==========================================================\n")
print(pooled[, .(method, k, OR = round(OR, 3), lo = round(lo, 3), hi = round(hi, 3),
                 P = signif(P, 3), Q = round(Q, 3), Q_p = round(Q_p, 2), I2 = round(I2, 1))])

## --- append to the manuscript numbers file ---------------------------------
txt <- c("", "===========================================================",
         "PRIMARY = IVW (LD-corrected). Added by 05_primary_LDcorrected_and_meta.R",
         format(Sys.time(), "%Y-%m-%d %H:%M"),
         "===========================================================", "")
for (k in c("t2d_fg", "htn_ukb", "sbp_ukb", "dbp_ukb", "htn_fg")) {
  for (meth in c("IVW (LD-corrected)", "MR-Egger (LD-corrected)",
                 "IVW (clumped r2<0.1)", "IVW (random effects)")) {
    x <- tab[key == k & method == meth]
    if (nrow(x)) txt <- c(txt, sprintf("[%s] %s | %s: %s", x$role, x$trait, meth, report(x)))
  }
  txt <- c(txt, "")
}
txt <- c(txt, "Pooled hypertension (UK Biobank + FinnGen, fixed effect):",
         capture.output(print(pooled)), "")
writeLines(txt, file.path(OUT, "Manuscript_numbers_LDcorrected.txt"))
fwrite(pooled, file.path(OUT, "tables", "Table_S5b_pooled_hypertension.csv"))

cat("\nWritten:\n  ", file.path(OUT, "Manuscript_numbers_LDcorrected.txt"),
    "\n  ", file.path(OUT, "tables", "Table_S5b_pooled_hypertension.csv"), "\n")

