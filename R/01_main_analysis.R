###############################################################################
#  SGLT2 (SLC5A2) drug-target Mendelian randomization - FULL RE-ANALYSIS
#  ---------------------------------------------------------------------------
#  One script, run top to bottom. It:
#    1. Rebuilds the exposure (14 SLC5A2 cis-variants, HbA1c GWAS ukb-d-30750_irnt)
#       ORIENTED TO HbA1c LOWERING (the proxy for SGLT2 inhibition).
#    2. Puts every outcome on an interpretable scale:
#         - Hypertension (Donertas 2021, BOLT-LMM linear 0/1 betas) -> log-odds
#         - SBP / DBP (ukb-b, SD units)                             -> SD (+ approx. mmHg)
#         - FinnGen binary traits (already log-odds)                -> unchanged
#    3. Discovery MR (UK Biobank outcomes): IVW (random + fixed), MR-Egger,
#       weighted median, simple/weighted mode, Cochran's Q, I2_GX, Egger intercept,
#       MR-PRESSO (attempted; not reported, as it assumes independent variants),
#       Steiger, leave-one-out, single-SNP.
#    4. LD correction: correlated-SNP IVW / MR-Egger (1000G EUR LD matrix) and
#       clumped-instrument sensitivity (r2 < 0.1, 0.01, 0.001).
#    5. Replication without UK Biobank (FinnGen hypertension; optional non-UKB BP).
#    6. Positive control (FinnGen type 2 diabetes).
#    7. Colocalization (+/-500 kb and +/-100 kb): coloc.abf, prior sensitivity,
#       coloc.susie with LD; instrument-vs-eQTL direction check.
#    8. Cross-checks: reproduces an earlier analysis (Table S15) to show the sign
#       issue; manual IVW/Egger vs TwoSampleMR; LOO bracketing; unit audit.
#    9. Publication figures (PDF vector + 600-dpi PNG + 600-dpi TIFF-LZW).
#   10. Supplementary tables (Excel workbook + Word document) and a text file of
#       manuscript-ready numbers.
#
#  Requirements: R >= 4.2, internet, OpenGWAS token in ~/.Renviron
#                (OPENGWAS_JWT=...; see https://api.opengwas.io)
#  Runtime: ~15-40 min (MR-PRESSO and API calls dominate).
###############################################################################

## ===========================================================================
## 0. PACKAGES
## ===========================================================================
cran_pkgs <- c("data.table", "ggplot2", "patchwork", "ggrepel", "openxlsx", "psych",
               "MendelianRandomization", "coloc", "susieR", "remotes", "officer", "flextable",
               "ieugwasr")
miss <- cran_pkgs[!cran_pkgs %in% rownames(installed.packages())]
if (length(miss)) install.packages(miss)
if (!"TwoSampleMR" %in% rownames(installed.packages()))
  install.packages("TwoSampleMR", repos = c("https://mrcieu.r-universe.dev", "https://cloud.r-project.org"))
if (!"MRPRESSO" %in% rownames(installed.packages()))
  remotes::install_github("rondolab/MR-PRESSO")

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork); library(ggrepel)
  library(openxlsx); library(TwoSampleMR); library(ieugwasr); library(coloc)
})

if (Sys.getenv("OPENGWAS_JWT") == "")
  stop("Set OPENGWAS_JWT in ~/.Renviron (usethis::edit_r_environ()), then restart R.")
invisible(ieugwasr::user())

## ===========================================================================
## 1. CONFIGURATION  (edit here only)
## ===========================================================================
OUT <- "SGLT2_MR_reanalysis"
dir.create(file.path(OUT, "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT, "tables"),  recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT, "intermediate"), recursive = TRUE, showWarnings = FALSE)
set.seed(2026)

EXPOSURE_ID    <- "ukb-d-30750_irnt"   # HbA1c, UK Biobank (Neale), inverse-rank normalised
EXPOSURE_N     <- 344182
EXPOSURE_LABEL <- "HbA1c lowering via SLC5A2"
INSTRUMENTS <- c("rs2070896", "rs11150620", "rs8050328", "rs2454908", "rs116943658",
                 "rs28641848", "rs9926717", "rs111510548", "rs3116150", "rs6565234",
                 "rs8057207", "rs67464975", "rs28692853", "rs13334492")

# --- Scale constants used ONLY for approximate clinical translation (verify!) ---
# Replace with the SD in your analytic sample (UK Biobank Data-Fields 30750, 4080, 4079).
HBA1C_SD_MMOLMOL <- 6.7    # UK Biobank Data-Field 30750: mean 36.1, SD 6.75 mmol/mol (~0.6 %-points)
SBP_SD_MMHG      <- 19.5   # UK Biobank Data-Field 4080: mean 138.6, SD 19.53 mmHg
DBP_SD_MMHG      <- 10.6   # UK Biobank Data-Field 4079: mean 81.6, SD 10.56 mmHg

# --- Outcomes ---------------------------------------------------------------
# scale: "linear_prob" = BOLT-LMM 0/1 betas (converted to log-odds: beta / [s(1-s)],
#        Lloyd-Jones et al., Genetics 2018); "logOR"; "SD".
OUTCOMES <- list(
  htn_ukb = list(id = "ebi-a-GCST90038604", trait = "Hypertension", source = "UK Biobank (Donertas 2021)",
                 type = "binary", scale = "linear_prob", ncase = 129909, ncontrol = 354689,
                 role = "Discovery", ukb_overlap = "Complete (UK Biobank)"),
  sbp_ukb = list(id = "ukb-b-20175", trait = "Systolic BP", source = "UK Biobank (MRC-IEU)",
                 type = "continuous", scale = "SD", n = 436419, sd_raw = SBP_SD_MMHG,
                 role = "Discovery", ukb_overlap = "Complete (UK Biobank)"),
  dbp_ukb = list(id = "ukb-b-7992", trait = "Diastolic BP", source = "UK Biobank (MRC-IEU)",
                 type = "continuous", scale = "SD", n = 436424, sd_raw = DBP_SD_MMHG,
                 role = "Discovery", ukb_overlap = "Complete (UK Biobank)"),
  htn_fg  = list(id = "finn-b-I9_HYPTENS", trait = "Hypertension", source = "FinnGen R5",
                 type = "binary", scale = "logOR", ncase = 55917, ncontrol = 162837,
                 role = "Replication", ukb_overlap = "None"),
  t2d_fg  = list(id = "finn-b-E4_DM2", trait = "Type 2 diabetes", source = "FinnGen R5",
                 type = "binary", scale = "logOR", ncase = NA, ncontrol = NA,
                 role = "Positive control", ukb_overlap = "None")
)

# Optional non-UK Biobank blood pressure replication. Section 5 writes candidate
# OpenGWAS datasets to tables/candidate_nonUKB_BP_datasets.csv - pick IDs that
# exclude UK Biobank, fill them in here and re-run. Leave NA to skip.
REPL_BP <- list(
  sbp_rep = list(id = NA, trait = "Systolic BP", source = "Non-UKB (set me)", type = "continuous",
                 scale = "SD", n = NA, sd_raw = SBP_SD_MMHG, role = "Replication", ukb_overlap = "None"),
  dbp_rep = list(id = NA, trait = "Diastolic BP", source = "Non-UKB (set me)", type = "continuous",
                 scale = "SD", n = NA, sd_raw = DBP_SD_MMHG, role = "Replication", ukb_overlap = "None")
)
# NOTE: if the chosen BP dataset is in mmHg (not SD), set scale = "mmHg" and sd_raw = NA.

# Optional: a locally downloaded FinnGen summary-statistics file (e.g. R12 I9_HYPTENS,
# https://www.finngen.fi/en/access_results). Set file = NA to skip.
FINNGEN_LOCAL <- list(key = "htn_fg_local", file = NA, trait = "Hypertension",
                      source = "FinnGen (local release)", type = "binary", scale = "logOR",
                      ncase = NA, ncontrol = NA, role = "Replication", ukb_overlap = "None")

MR_METHODS    <- c("mr_ivw", "mr_ivw_fe", "mr_egger_regression", "mr_weighted_median",
                   "mr_simple_mode", "mr_weighted_mode")
PRESSO_NBDIST <- 10000
CLUMP_R2      <- c(0.1, 0.01, 0.001)
LD_PRUNE_R    <- 0.95        # near-duplicate SNPs (|r| > 0.95) dropped before correlated IVW
ALPHA_BONF    <- 0.05 / 3    # 3 primary outcomes

# --- Colocalization ------------------------------------------------------------
COLOC_CHR   <- 16
GENE_START  <- 31494323; GENE_END <- 31502181   # SLC5A2, GRCh37
COLOC_FLANKS <- c(500000, 100000)
COLOC_EXCLUDE <- c("rs8050500")   # isolated HbA1c spike without LD support (QC artefact)
COLOC_IDS <- c(eqtl = "eqtl-a-ENSG00000140675", hba1c = EXPOSURE_ID,
               htn_ukb = "ebi-a-GCST90038604", sbp_ukb = "ukb-b-20175",
               dbp_ukb = "ukb-b-7992", htn_fg = "finn-b-I9_HYPTENS")
COLOC_TYPES <- c(eqtl = "quant", hba1c = "quant", htn_ukb = "cc", sbp_ukb = "quant",
                 dbp_ukb = "quant", htn_fg = "cc")
COLOC_S     <- c(htn_ukb = 129909 / 484598, htn_fg = 55917 / 218754)
COLOC_LABELS <- c(eqtl = "SLC5A2 expression (eQTLGen)", hba1c = "HbA1c",
                  htn_ukb = "Hypertension (UKB)", sbp_ukb = "SBP (UKB)",
                  dbp_ukb = "DBP (UKB)", htn_fg = "Hypertension (FinnGen)")
RUN_SUSIE <- TRUE

# --- LD reference ---------------------------------------------------------------
# The OpenGWAS LD server is often overloaded (error 502). For a local, reproducible
# alternative: download http://fileserve.mrcieu.ac.uk/ld/1kg.v3.tgz, unzip it, and set
# LD_BFILE to the EUR prefix (e.g. "ld_ref/EUR"). Leave NA to use the API.
LD_BFILE <- NA   # e.g. "path/to/1kg.v3/EUR"; NA uses the OpenGWAS LD API

# Values from the earlier analysis (reported in Table S15) - used for cross-check only
ORIGINAL_TABLE3 <- data.table(
  outcome_key = c("htn_ukb", "sbp_ukb", "dbp_ukb"),
  original_IVW_beta = c(-0.061344411, -0.590316538, -0.393779324),
  original_IVW_p    = c(0.000810128, 1.66e-33, 7.28e-16),
  original_nsnp     = c(14, 12, 12))

## ===========================================================================
## 2. HELPERS: styling, saving, small statistics
## ===========================================================================
# Validated categorical palette (colour-blind separation checked); always paired
# with shapes/line types so identity never relies on colour alone.
PAL <- c(blue = "#2a78d6", orange = "#eb6834", aqua = "#1baf7a", yellow = "#eda100",
         magenta = "#e87ba4", violet = "#4a3aa7", red = "#e34948", grey = "#8c8c8c")
METHOD_COLS <- c("IVW (random effects)" = PAL[["blue"]], "IVW (LD-corrected)" = PAL[["violet"]],
                 "IVW (clumped r2<0.1)" = PAL[["aqua"]], "Weighted median" = PAL[["orange"]],
                 "MR-Egger" = PAL[["magenta"]], "Weighted mode" = PAL[["yellow"]])
METHOD_SHAPES <- c("IVW (random effects)" = 16, "IVW (LD-corrected)" = 15, "IVW (clumped r2<0.1)" = 18,
                   "Weighted median" = 17, "MR-Egger" = 25, "Weighted mode" = 4)
ROLE_COLS <- c(Discovery = PAL[["blue"]], Replication = PAL[["orange"]], `Positive control` = PAL[["aqua"]])

theme_pub <- function(base = 9) {
  theme_classic(base_size = base, base_family = "sans") +
    theme(axis.text = element_text(colour = "grey15"), axis.line = element_line(linewidth = 0.3),
          axis.ticks = element_line(linewidth = 0.3), strip.background = element_blank(),
          strip.text = element_text(face = "bold", hjust = 0), legend.position = "bottom",
          legend.key.size = unit(10, "pt"), panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.25),
          plot.title = element_text(face = "bold", size = base + 1), plot.tag = element_text(face = "bold"))
}

FIG_SIZES <- list()
save_fig <- function(p, name, w = 180, h = 120) {   # w, h in mm (180 mm = double column)
  base <- file.path(OUT, "figures", name)
  FIG_SIZES[[name]] <<- c(w, h)
  ggsave(paste0(base, ".pdf"), p, width = w, height = h, units = "mm", device = grDevices::pdf, useDingbats = FALSE)
  ggsave(paste0(base, ".png"), p, width = w, height = h, units = "mm", dpi = 600, bg = "white")
  ggsave(paste0(base, ".tiff"), p, width = w, height = h, units = "mm", dpi = 600, compression = "lzw", bg = "white")
  message("  saved figure: ", name)
}

fmt_p <- function(p) ifelse(is.na(p), NA_character_, ifelse(p < 1e-3, formatC(p, format = "e", digits = 2), formatC(p, format = "f", digits = 3)))
ci_lo <- function(b, se) b - qnorm(0.975) * se
ci_hi <- function(b, se) b + qnorm(0.975) * se

isq_gx <- function(b, se) {            # Bowden et al. 2016
  b <- abs(b); w <- 1 / se^2; bw <- sum(w * b) / sum(w); Q <- sum(w * (b - bw)^2); k <- length(b)
  if (Q <= 0) return(NA_real_); max(0, (Q - (k - 1)) / Q)
}

# Manual estimators (independent cross-check of TwoSampleMR)
manual_ivw <- function(bx, by, sy) {
  w <- bx^2 / sy^2; b <- sum(bx * by / sy^2) / sum(w); se_fe <- 1 / sqrt(sum(w))
  fit <- lm(by ~ bx - 1, weights = 1 / sy^2); sig <- summary(fit)$sigma
  data.table(b = b, se_fixed = se_fe, se_mre = se_fe * max(1, sig), Q = sum((by - b * bx)^2 / sy^2))
}
manual_egger <- function(bx, by, sy) {
  s <- sign(bx); bx <- abs(bx); by <- by * s
  fit <- lm(by ~ bx, weights = 1 / sy^2); cf <- summary(fit)$coefficients; sig <- summary(fit)$sigma
  data.table(b = cf[2, 1], se = cf[2, 2] / min(1, sig), intercept = cf[1, 1])
}
manual_wm <- function(bx, by, sx, sy) {
  r <- by / bx; ser <- sqrt(sy^2 / bx^2 + by^2 * sx^2 / bx^4); w <- 1 / ser^2
  o <- order(r); r <- r[o]; w <- w[o] / sum(w); cw <- cumsum(w) - 0.5 * w
  i <- max(which(cw < 0.5)); r[i] + (r[i + 1] - r[i]) * (0.5 - cw[i]) / (cw[i + 1] - cw[i])
}

# LD fetcher: local PLINK reference if LD_BFILE is set, otherwise the OpenGWAS API with
# patient retries (server 502 = overloaded) and an on-disk cache so each matrix is fetched once.
LD_RETRIES <- 6; LD_WAIT_SEC <- 30
ld_fetch <- function(snps) {
  if (!is.na(LD_BFILE)) {
    if (!requireNamespace("plinkbinr", quietly = TRUE)) remotes::install_github("explodecomputer/plinkbinr")
    return(ieugwasr::ld_matrix_local(snps, bfile = LD_BFILE, plink_bin = plinkbinr::get_plink_exe(), with_alleles = TRUE))
  }
  key <- paste0(length(snps), "_", sum(as.numeric(utf8ToInt(paste(sort(snps), collapse = "")))))
  cache <- file.path(OUT, "intermediate", paste0("ld_cache_", key, ".rds"))
  if (file.exists(cache)) { message("   LD matrix loaded from cache"); return(readRDS(cache)) }
  for (i in seq_len(LD_RETRIES)) {
    ld <- tryCatch(ieugwasr::ld_matrix(snps, pop = "EUR", with_alleles = TRUE), error = function(e) e)
    if (!inherits(ld, "error")) { saveRDS(ld, cache); return(ld) }
    message(sprintf("   LD server busy (attempt %d/%d): %s - waiting %d s", i, LD_RETRIES, conditionMessage(ld), LD_WAIT_SEC * i))
    Sys.sleep(LD_WAIT_SEC * i)
  }
  stop("LD server unavailable after ", LD_RETRIES, " attempts; try later or set LD_BFILE (local reference).")
}

## ===========================================================================
## 3. EXPOSURE: 14 SLC5A2 variants, oriented to HbA1c LOWERING
## ===========================================================================
message("\n== 3. Exposure ==")
exp_raw_assoc <- as.data.frame(ieugwasr::associations(variants = INSTRUMENTS, id = EXPOSURE_ID, proxies = 0))
exp_raw <- format_data(exp_raw_assoc, type = "exposure", snp_col = "rsid", beta_col = "beta", se_col = "se",
                       eaf_col = "eaf", effect_allele_col = "ea", other_allele_col = "nea", pval_col = "p",
                       samplesize_col = "n", chr_col = "chr", pos_col = "position")
exp_raw$samplesize.exposure[is.na(exp_raw$samplesize.exposure)] <- EXPOSURE_N
exp_raw$id.exposure <- "hba1c"; exp_raw$exposure <- "HbA1c (as in original analysis)"

# KEY CORRECTION: multiply by -1 so every estimate is "per 1-SD HbA1c LOWERING",
# i.e. the direction that mimics SGLT2 inhibition. (Swapping which allele is the
# effect allele does NOT change the sign of the ratio estimate - only this does.)
exp_dat <- exp_raw
exp_dat$beta.exposure <- -exp_dat$beta.exposure
exp_dat$exposure <- EXPOSURE_LABEL

instr_tab <- as.data.table(exp_dat)[, .(SNP, chr = chr.exposure, pos = pos.exposure,
  effect_allele = effect_allele.exposure, other_allele = other_allele.exposure, eaf = eaf.exposure,
  beta_HbA1c_lowering_SD = beta.exposure, se = se.exposure, p = pval.exposure,
  F_statistic = (beta.exposure / se.exposure)^2,
  R2 = 2 * eaf.exposure * (1 - eaf.exposure) * beta.exposure^2)][order(pos)]
message(sprintf("  %d instruments | mean F = %.1f | min F = %.1f | total R2 (if independent) = %.4f%%",
                nrow(instr_tab), mean(instr_tab$F_statistic), min(instr_tab$F_statistic), 100 * sum(instr_tab$R2)))
missing_instr <- setdiff(INSTRUMENTS, exp_dat$SNP)
if (length(missing_instr)) warning("Instruments not found in exposure GWAS: ", paste(missing_instr, collapse = ", "))

# --- LD matrix among instruments (1000G EUR), aligned to exposure effect alleles ---
message("  LD matrix (1000G EUR)")
get_aligned_ld <- function(snps, ea, oa) {
  ld <- tryCatch(ld_fetch(snps),
                 error = function(e) { warning("LD matrix failed: ", conditionMessage(e)); NULL })
  if (is.null(ld)) return(NULL)
  nm <- do.call(rbind, strsplit(rownames(ld), "_"))
  idx <- match(nm[, 1], snps)
  sgn <- ifelse(nm[, 2] == ea[idx] & nm[, 3] == oa[idx], 1,
                ifelse(nm[, 2] == oa[idx] & nm[, 3] == ea[idx], -1, NA))
  ok <- !is.na(sgn)
  R <- ld[ok, ok, drop = FALSE] * outer(sgn[ok], sgn[ok])
  dimnames(R) <- list(nm[ok, 1], nm[ok, 1]); R
}
LD_R <- get_aligned_ld(exp_dat$SNP, exp_dat$effect_allele.exposure, exp_dat$other_allele.exposure)
if (!is.null(LD_R)) {
  message("  ", nrow(LD_R), " of ", nrow(exp_dat), " instruments in LD reference; max pairwise r2 = ",
          round(max((LD_R[upper.tri(LD_R)])^2), 2))
  fwrite(as.data.table(LD_R, keep.rownames = "SNP"), file.path(OUT, "intermediate", "LD_matrix_instruments.csv"))
}

# Greedy clumping on the LD matrix (identical logic to PLINK: index SNP = lowest P)
clump_from_ld <- function(snps, pvals, r2_thr) {
  if (is.null(LD_R)) return(snps)
  inref <- snps[snps %in% rownames(LD_R)]
  o <- inref[order(pvals[match(inref, snps)])]; kept <- character()
  for (s in o) if (!length(kept) || max(LD_R[s, kept]^2) < r2_thr) kept <- c(kept, s)
  kept
}

## ===========================================================================
## 4. MR ENGINE
## ===========================================================================
fill_cfg <- function(key, cfg) {
  cfg$key <- key
  if (!is.na(cfg$id)) {
    gi <- tryCatch(as.data.table(ieugwasr::gwasinfo(cfg$id)), error = function(e) NULL)
    if (!is.null(gi) && nrow(gi)) {
      if (cfg$type == "binary") {
        if (is.null(cfg$ncase) || is.na(cfg$ncase)) cfg$ncase <- suppressWarnings(as.numeric(gi$ncase))
        if (is.null(cfg$ncontrol) || is.na(cfg$ncontrol)) cfg$ncontrol <- suppressWarnings(as.numeric(gi$ncontrol))
      } else if (is.null(cfg$n) || is.na(cfg$n)) cfg$n <- suppressWarnings(as.numeric(gi$sample_size))
      cfg$unit_opengwas <- if ("unit" %in% names(gi)) as.character(gi$unit) else NA
      cfg$population <- if ("population" %in% names(gi)) as.character(gi$population) else NA
    }
  }
  if (cfg$type == "binary") { cfg$n <- cfg$ncase + cfg$ncontrol; cfg$s <- cfg$ncase / cfg$n }
  cfg$label <- paste0(cfg$trait, " - ", cfg$source)
  cfg
}

read_local_finngen <- function(cfg, snps) {
  d <- fread(cfg$file)
  setnames(d, sub("^#", "", names(d)))
  d <- d[rsids %in% snps]
  if (!nrow(d)) return(NULL)
  d <- as.data.frame(d[, .(SNP = rsids, beta = beta, se = sebeta, eaf = af_alt, effect_allele = alt,
                           other_allele = ref, pval = pval)])
  format_data(d, type = "outcome", snp_col = "SNP", beta_col = "beta", se_col = "se", eaf_col = "eaf",
              effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "pval")
}

get_outcome <- function(cfg, snps) {
  out <- if (!is.null(cfg$file) && !is.na(cfg$file)) read_local_finngen(cfg, snps) else
    tryCatch(extract_outcome_data(snps = snps, outcomes = cfg$id, proxies = TRUE, rsq = 0.8,
                                  align_alleles = 1, palindromes = 1, maf_threshold = 0.3),
             error = function(e) { warning(cfg$key, ": ", conditionMessage(e)); NULL })
  if (is.null(out) || !nrow(out)) return(NULL)
  out$beta_as_downloaded <- out$beta.outcome; out$se_as_downloaded <- out$se.outcome
  if (cfg$scale == "linear_prob") {           # BOLT-LMM 0/1 -> log-odds (Lloyd-Jones 2018)
    k <- cfg$s * (1 - cfg$s)
    out$beta.outcome <- out$beta.outcome / k; out$se.outcome <- out$se.outcome / k
  }
  if (cfg$type == "continuous" && all(is.na(out$samplesize.outcome))) out$samplesize.outcome <- cfg$n
  out$outcome <- cfg$label; out$id.outcome <- cfg$key
  out
}

run_presso <- function(dat) {
  if (!requireNamespace("MRPRESSO", quietly = TRUE) || nrow(dat) < 4) return(NULL)
  set.seed(2026)
  r <- tryCatch(MRPRESSO::mr_presso(BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure",
                  SdOutcome = "se.outcome", SdExposure = "se.exposure", OUTLIERtest = TRUE,
                  DISTORTIONtest = TRUE, data = as.data.frame(dat), NbDistribution = PRESSO_NBDIST,
                  SignifThreshold = 0.05), error = function(e) { message("  MR-PRESSO failed: ", conditionMessage(e)); NULL })
  if (is.null(r)) return(NULL)
  num <- function(x) suppressWarnings(as.numeric(gsub("<", "", as.character(x))))
  gt <- r$`MR-PRESSO results`$`Global Test`
  ot <- r$`MR-PRESSO results`$`Outlier Test`
  outl <- if (!is.null(ot) && "Pvalue" %in% names(ot)) dat$SNP[which(num(ot$Pvalue) < 0.05)] else character()
  mm <- as.data.table(r$`Main MR results`)
  data.table(global_RSSobs = num(gt$RSSobs), global_p = num(gt$Pvalue),
             n_outliers = length(outl), outliers = if (length(outl)) paste(outl, collapse = ";") else "None",
             raw_beta = num(mm[1, 3]), raw_se = num(mm[1, 4]), raw_p = num(mm[1, 6]),
             corrected_beta = if (nrow(mm) > 1) num(mm[2, 3]) else NA_real_,
             corrected_p = if (nrow(mm) > 1) num(mm[2, 6]) else NA_real_,
             distortion_p = tryCatch(num(r$`MR-PRESSO results`$`Distortion Test`$Pvalue), error = function(e) NA_real_))
}

run_steiger <- function(dat, cfg) {
  n_exp <- dat$samplesize.exposure
  r_exp <- get_r_from_bsen(dat$beta.exposure, dat$se.exposure, n_exp)
  if (cfg$type == "binary") {
    if (is.na(cfg$ncase)) return(NULL)
    af <- ifelse(is.na(dat$eaf.outcome), dat$eaf.exposure, dat$eaf.outcome)
    r_out <- get_r_from_lor(dat$beta.outcome, af, cfg$ncase, cfg$ncontrol, prevalence = cfg$s, model = "logit")
    n_out <- cfg$n
  } else {
    n_out <- ifelse(is.na(dat$samplesize.outcome), cfg$n, dat$samplesize.outcome)
    r_out <- get_r_from_bsen(dat$beta.outcome, dat$se.outcome, n_out)
  }
  st <- tryCatch(mr_steiger(p_exp = dat$pval.exposure, p_out = dat$pval.outcome, n_exp = n_exp,
                            n_out = n_out, r_exp = r_exp, r_out = r_out), error = function(e) NULL)
  if (is.null(st)) return(NULL)
  data.table(r2_exposure = st$r2_exp, r2_outcome = st$r2_out,
             correct_direction = st$correct_causal_direction, steiger_p = st$steiger_test)
}

run_ld_aware <- function(dat) {
  if (is.null(LD_R)) return(NULL)
  d <- as.data.table(dat)[SNP %in% rownames(LD_R)]
  R <- LD_R[d$SNP, d$SNP, drop = FALSE]
  o <- order(d$pval.exposure); kept <- integer()
  for (i in o) if (!length(kept) || max(abs(R[i, kept])) < LD_PRUNE_R) kept <- c(kept, i)
  d <- d[sort(kept)]; R <- R[d$SNP, d$SNP, drop = FALSE]
  if (nrow(d) < 3) return(NULL)
  inp <- MendelianRandomization::mr_input(bx = d$beta.exposure, bxse = d$se.exposure, by = d$beta.outcome,
                                          byse = d$se.outcome, correlation = R, snps = d$SNP)
  ivw <- tryCatch(MendelianRandomization::mr_ivw(inp, correl = TRUE), error = function(e) NULL)
  egg <- tryCatch(MendelianRandomization::mr_egger(inp, correl = TRUE), error = function(e) NULL)
  rbind(
    if (!is.null(ivw)) data.table(method = "IVW (LD-corrected)", nsnp = nrow(d), b = ivw@Estimate, se = ivw@StdError,
                                  pval = ivw@Pvalue, intercept = NA_real_, intercept_p = NA_real_),
    if (!is.null(egg)) data.table(method = "MR-Egger (LD-corrected)", nsnp = nrow(d), b = egg@Estimate,
                                  se = egg@StdError.Est, pval = egg@Pvalue.Est, intercept = egg@Intercept,
                                  intercept_p = egg@Pvalue.Int))
}

run_clumped <- function(dat) {
  rbindlist(lapply(CLUMP_R2, function(r2) {
    keep <- clump_from_ld(dat$SNP, dat$pval.exposure, r2)
    d <- dat[dat$SNP %in% keep, ]
    if (!nrow(d)) return(NULL)
    m <- suppressMessages(mr(d, method_list = if (nrow(d) == 1) "mr_wald_ratio" else "mr_ivw"))
    data.table(method = sprintf("IVW (clumped r2<%s)", r2), nsnp = m$nsnp, b = m$b, se = m$se, pval = m$pval,
               snps = paste(keep, collapse = ";"))
  }))
}

run_mr_block <- function(cfg, exposure = exp_dat, full = TRUE) {
  message("  -> ", cfg$key, " (", cfg$id, ")")
  out <- get_outcome(cfg, exposure$SNP)
  if (is.null(out)) { message("     no outcome data; skipped"); return(NULL) }
  dat <- harmonise_data(exposure, out, action = 2)
  dat <- dat[dat$mr_keep, ]
  if (nrow(dat) < 2) { message("     <2 SNPs after harmonisation; skipped"); return(NULL) }
  res <- list(cfg = cfg, dat = dat,
              mr = as.data.table(mr(dat, method_list = MR_METHODS)),
              het = as.data.table(mr_heterogeneity(dat)),
              pleio = as.data.table(mr_pleiotropy_test(dat)),
              loo = as.data.table(mr_leaveoneout(dat)),
              single = as.data.table(mr_singlesnp(dat)),
              isq = isq_gx(dat$beta.exposure, dat$se.exposure))
  if (full) {
    res$presso <- run_presso(dat)
    res$steiger <- run_steiger(dat, cfg)
    res$ld <- run_ld_aware(dat)
    res$clump <- run_clumped(dat)
  }
  res
}

# Convert estimates to the reporting scale for each outcome
to_report <- function(b, se, cfg) {
  if (cfg$type == "binary") {
    data.table(scale = "OR per 1-SD lower HbA1c", est = exp(b), lo = exp(ci_lo(b, se)), hi = exp(ci_hi(b, se)))
  } else if (cfg$scale == "mmHg") {
    data.table(scale = "mmHg per 1-SD lower HbA1c", est = b, lo = ci_lo(b, se), hi = ci_hi(b, se))
  } else {
    data.table(scale = "SD per 1-SD lower HbA1c", est = b, lo = ci_lo(b, se), hi = ci_hi(b, se))
  }
}
approx_mmHg <- function(b, se, cfg) {
  if (cfg$type == "continuous" && cfg$scale == "SD" && !is.null(cfg$sd_raw) && !is.na(cfg$sd_raw))
    sprintf("%.2f (%.2f, %.2f)", b * cfg$sd_raw, ci_lo(b, se) * cfg$sd_raw, ci_hi(b, se) * cfg$sd_raw) else NA_character_
}

## ===========================================================================
## 5. RUN DISCOVERY, REPLICATION, POSITIVE CONTROL
## ===========================================================================
message("\n== 5. MR analyses ==")
cfgs <- mapply(fill_cfg, names(OUTCOMES), OUTCOMES, SIMPLIFY = FALSE)
for (k in names(REPL_BP)) if (!is.na(REPL_BP[[k]]$id)) cfgs[[k]] <- fill_cfg(k, REPL_BP[[k]])
if (!is.na(FINNGEN_LOCAL$file)) { fl <- FINNGEN_LOCAL; fl$id <- NA; cfgs[[fl$key]] <- fill_cfg(fl$key, fl) }

RES <- list()
for (k in names(cfgs)) RES[[k]] <- run_mr_block(cfgs[[k]])
RES <- Filter(Negate(is.null), RES)
saveRDS(RES, file.path(OUT, "intermediate", "mr_results_all.rds"))

# Candidate non-UKB blood pressure datasets for replication
message("  Searching OpenGWAS for non-UKB blood pressure datasets ...")
cand <- tryCatch({
  gi <- as.data.table(ieugwasr::gwasinfo())
  gi[grepl("systolic|diastolic", trait, ignore.case = TRUE) &
       !grepl("^ukb-", id) & !grepl("UK Biobank|UKB", paste(consortium, note), ignore.case = TRUE),
     intersect(c("id", "trait", "author", "consortium", "population", "sample_size", "year", "unit", "pmid", "note"), names(gi)), with = FALSE][order(-sample_size)]
}, error = function(e) NULL)
if (!is.null(cand)) fwrite(cand, file.path(OUT, "tables", "candidate_nonUKB_BP_datasets.csv"))
message("  -> check each candidate's paper: exclude any meta-analysis containing UK Biobank (e.g. Evangelou 2018 / ieu-b-38/39).")

## ===========================================================================
## 6. RESULT TABLES
## ===========================================================================
method_name <- c("Inverse variance weighted" = "IVW (random effects)",
                 "Inverse variance weighted (fixed effects)" = "IVW (fixed effects)",
                 "MR Egger" = "MR-Egger", "Weighted median" = "Weighted median",
                 "Simple mode" = "Simple mode", "Weighted mode" = "Weighted mode", "Wald ratio" = "Wald ratio")

main_tab <- rbindlist(lapply(RES, function(r) {
  cfg <- r$cfg
  m <- r$mr[, .(method = method_name[method], nsnp, b, se, pval)]
  if (!is.null(r$ld))    m <- rbind(m, r$ld[, .(method, nsnp, b, se, pval)])
  if (!is.null(r$clump)) m <- rbind(m, r$clump[, .(method, nsnp, b, se, pval)])
  m[, c("scale", "est", "lo", "hi") := to_report(b, se, cfg)]
  m[, approx_mmHg := approx_mmHg(b, se, cfg)]
  m[, `:=`(outcome_key = cfg$key, role = cfg$role, outcome = cfg$trait, source = cfg$source,
           ukb_overlap = cfg$ukb_overlap, beta_scale = ifelse(cfg$type == "binary", "log-odds", cfg$scale))]
  m
}), fill = TRUE)
main_tab[, bonferroni_sig := role == "Discovery" & grepl("^IVW \\(random", method) & pval < ALPHA_BONF]
setcolorder(main_tab, c("role", "outcome", "source", "outcome_key", "method", "nsnp", "b", "se", "pval", "beta_scale", "scale", "est", "lo", "hi"))

het_tab <- rbindlist(lapply(RES, function(r) r$het[, .(outcome_key = r$cfg$key, outcome = r$cfg$label, method, Q, Q_df, Q_pval,
                                                          I2_GX = r$isq)]))
pleio_tab <- rbindlist(lapply(RES, function(r) {
  x <- r$pleio[, .(outcome_key = r$cfg$key, outcome = r$cfg$label, egger_intercept, egger_intercept_se = se, egger_intercept_p = pval)]
  if (!is.null(r$presso)) x <- cbind(x, r$presso) ; x }), fill = TRUE)
steiger_tab <- rbindlist(lapply(RES, function(r) if (!is.null(r$steiger)) cbind(data.table(outcome_key = r$cfg$key, outcome = r$cfg$label), r$steiger)), fill = TRUE)
loo_tab <- rbindlist(lapply(RES, function(r) r$loo[, .(outcome_key = r$cfg$key, outcome = r$cfg$label, SNP, b, se, p)]))
single_tab <- rbindlist(lapply(RES, function(r) r$single[, .(outcome_key = r$cfg$key, outcome = r$cfg$label, SNP, b, se, p)]))
harm_tab <- rbindlist(lapply(RES, function(r) as.data.table(r$dat)[, .(outcome_key = r$cfg$key, outcome = r$cfg$label, SNP,
  effect_allele = effect_allele.exposure, other_allele = other_allele.exposure, eaf_exposure = eaf.exposure,
  beta_exposure_HbA1c_lowering = beta.exposure, se_exposure = se.exposure, p_exposure = pval.exposure,
  eaf_outcome = eaf.outcome, beta_outcome_analysed = beta.outcome, se_outcome_analysed = se.outcome,
  beta_outcome_downloaded = beta_as_downloaded, p_outcome = pval.outcome,
  proxy_used = if ("proxy.outcome" %in% names(r$dat)) proxy.outcome else NA)]), fill = TRUE)
dropped_tab <- rbindlist(lapply(RES, function(r) data.table(outcome_key = r$cfg$key, outcome = r$cfg$label,
  n_used = nrow(r$dat), not_used = paste(setdiff(INSTRUMENTS, r$dat$SNP), collapse = ";"))))

## ===========================================================================
## 7. CROSS-CHECKS
## ===========================================================================
message("\n== 7. Cross-checks ==")
# (a) Reproduce the ORIGINAL analysis: un-flipped exposure, un-converted outcomes
orig <- rbindlist(lapply(c("htn_ukb", "sbp_ukb", "dbp_ukb"), function(k) {
  cfg <- cfgs[[k]]; if (is.null(cfg)) return(NULL)
  cfg0 <- cfg; cfg0$scale <- if (cfg$scale == "linear_prob") "as_downloaded" else cfg$scale
  out <- get_outcome(cfg0, exp_raw$SNP); if (is.null(out)) return(NULL)
  d <- harmonise_data(exp_raw, out, action = 2); d <- d[d$mr_keep, ]
  m <- as.data.table(mr(d, method_list = "mr_ivw"))
  corrected <- main_tab[outcome_key == k & method == "IVW (random effects)"]
  data.table(outcome_key = k, reproduced_original_IVW_beta = m$b, reproduced_original_p = m$pval, nsnp = m$nsnp,
             corrected_IVW_beta_per_SD_lower_HbA1c = corrected$b, corrected_scale = corrected$beta_scale,
             corrected_p = corrected$pval)
}))
orig <- merge(ORIGINAL_TABLE3, orig, by = "outcome_key", all = TRUE)
orig[, sign_flipped_vs_original := sign(original_IVW_beta) != sign(corrected_IVW_beta_per_SD_lower_HbA1c)]
orig[, interpretation := fifelse(sign_flipped_vs_original,
  "Original estimate was per 1-SD HIGHER HbA1c; corrected direction reverses the conclusion",
  "Direction unchanged")]
print(orig)

# (b) Manual estimators vs TwoSampleMR; (c) LOO must bracket the full IVW estimate
manual_tab <- rbindlist(lapply(RES, function(r) {
  d <- r$dat; mi <- manual_ivw(d$beta.exposure, d$beta.outcome, d$se.outcome)
  me <- if (nrow(d) >= 3) manual_egger(d$beta.exposure, d$beta.outcome, d$se.outcome) else data.table(b = NA, se = NA, intercept = NA)
  wm <- manual_wm(d$beta.exposure, d$beta.outcome, d$se.exposure, d$se.outcome)
  tsm <- r$mr
  loo <- r$loo[!grepl("^All", SNP)]
  full <- tsm[method == "Inverse variance weighted", b]
  data.table(outcome_key = r$cfg$key, outcome = r$cfg$label, nsnp = nrow(d),
             IVW_TwoSampleMR = full, IVW_manual = mi$b, IVW_se_TwoSampleMR = tsm[method == "Inverse variance weighted", se],
             IVW_se_manual_MRE = mi$se_mre,
             Egger_TwoSampleMR = tsm[method == "MR Egger", b], Egger_manual = me$b,
             WM_TwoSampleMR = tsm[method == "Weighted median", b], WM_manual = wm,
             LOO_min = min(loo$b), LOO_max = max(loo$b),
             LOO_brackets_full_IVW = full >= min(loo$b) - 1e-10 & full <= max(loo$b) + 1e-10)
}))
manual_tab[, IVW_agree := abs(IVW_TwoSampleMR - IVW_manual) < 1e-6]
print(manual_tab[, .(outcome_key, IVW_TwoSampleMR, IVW_manual, IVW_agree, LOO_brackets_full_IVW)])

# (d) Unit audit
unit_tab <- rbindlist(lapply(cfgs, function(cfg) data.table(outcome_key = cfg$key, id = cfg$id, trait = cfg$trait, source = cfg$source,
  role = cfg$role, n = cfg$n, ncase = if (cfg$type == "binary") cfg$ncase else NA, ncontrol = if (cfg$type == "binary") cfg$ncontrol else NA,
  population = if (!is.null(cfg$population)) cfg$population else NA,
  unit_reported_by_OpenGWAS = if (!is.null(cfg$unit_opengwas)) cfg$unit_opengwas else NA,
  scale_as_downloaded = cfg$scale,
  analysed_scale = ifelse(cfg$type == "binary", "log-odds", cfg$scale),
  conversion = ifelse(cfg$scale == "linear_prob", sprintf("beta and SE divided by s(1-s) = %.4f", cfg$s * (1 - cfg$s)), "none"),
  reported_as = ifelse(cfg$type == "binary", "OR per 1-SD lower HbA1c", "SD (and approx. mmHg) per 1-SD lower HbA1c"),
  UKB_overlap_with_exposure = cfg$ukb_overlap)), fill = TRUE)
unit_tab <- rbind(data.table(outcome_key = "exposure", id = EXPOSURE_ID, trait = "HbA1c (IRNT)", source = "UK Biobank (Neale lab)",
  role = "Exposure", n = EXPOSURE_N, scale_as_downloaded = "SD (inverse-rank normalised); effect allele coded",
  analysed_scale = "SD, multiplied by -1", conversion = "sign reversed -> per 1-SD LOWER HbA1c",
  reported_as = sprintf("per 1-SD lower HbA1c (~%.1f mmol/mol)", HBA1C_SD_MMOLMOL)), unit_tab, fill = TRUE)

## ===========================================================================
## 8. COLOCALIZATION (+/-500 kb and +/-100 kb, with LD-based SuSiE)
## ===========================================================================
message("\n== 8. Colocalization ==")
clean_ss <- function(d) {
  d <- as.data.table(d)
  keep <- intersect(c("rsid", "position", "ea", "nea", "eaf", "beta", "se", "p", "n"), names(d)); d <- d[, ..keep]
  for (cc in c("eaf", "n")) if (!cc %in% names(d)) d[, (cc) := NA_real_]
  d[, `:=`(ea = toupper(ea), nea = toupper(nea), beta = as.numeric(beta), se = as.numeric(se), p = as.numeric(p),
           eaf = as.numeric(eaf), n = as.numeric(n), position = as.numeric(position))]
  d <- d[!is.na(beta) & !is.na(se) & se > 0 & !is.na(p) & grepl("^rs", rsid) & nchar(ea) == 1 & nchar(nea) == 1]
  d <- d[!duplicated(rsid) & !rsid %in% COLOC_EXCLUDE]; d[p == 0, p := 1e-300]; d
}
fetch_region <- function(id, from, to, chunk = 200000) {
  starts <- seq(from, to, by = chunk)
  rbindlist(lapply(starts, function(s) {
    r <- tryCatch(ieugwasr::associations(variants = sprintf("%d:%d-%d", COLOC_CHR, s, min(s + chunk - 1, to)), id = id, proxies = 0),
                  error = function(e) NULL)
    if (is.null(r) || !nrow(r)) NULL else as.data.table(r)
  }), fill = TRUE)
}
max_flank <- max(COLOC_FLANKS)
REG <- lapply(COLOC_IDS, function(id) { message("  region: ", id); clean_ss(fetch_region(id, GENE_START - max_flank, GENE_END + max_flank)) })
REG <- Filter(function(d) nrow(d) > 50, REG)
saveRDS(REG, file.path(OUT, "intermediate", "coloc_regional_sumstats.rds"))
N_REG <- sapply(names(REG), function(k) median(REG[[k]]$n, na.rm = TRUE))
N_REG[is.na(N_REG)] <- c(hba1c = EXPOSURE_N, htn_ukb = 484598, htn_fg = 218754)[names(N_REG)[is.na(N_REG)]]
MAF_REF <- rbindlist(lapply(REG, function(d) d[!is.na(eaf), .(rsid, maf = pmin(eaf, 1 - eaf))]))[, .(maf = maf[1]), by = rsid]

harm_pair <- function(d1, d2) {
  m <- merge(d1, d2, by = "rsid", suffixes = c(".1", ".2"))
  m[, st := fifelse(ea.1 == ea.2 & nea.1 == nea.2, "same", fifelse(ea.1 == nea.2 & nea.1 == ea.2, "flip", "bad"))]
  m <- m[st != "bad"]; m[st == "flip", `:=`(beta.2 = -beta.2, ea.2 = ea.1, nea.2 = nea.1)]
  m <- merge(m, MAF_REF, by = "rsid"); m <- m[maf > 0.01]
  pal <- (m$ea.1 %in% c("A", "T") & m$nea.1 %in% c("A", "T")) | (m$ea.1 %in% c("C", "G") & m$nea.1 %in% c("C", "G"))
  m <- m[!(pal & maf > 0.42)]; setorder(m, position.1); m
}
coloc_ds <- function(m, sfx, k, susie = FALSE) {
  D <- list(snp = m$rsid, position = m$position.1, MAF = m$maf, N = N_REG[[k]], type = COLOC_TYPES[[k]])
  if (D$type == "cc") D$s <- COLOC_S[[k]]
  if (k == "htn_ukb" && !susie) D$pvalues <- m[[paste0("p", sfx)]]   # linear-scale betas: use P + MAF
  else { D$beta <- m[[paste0("beta", sfx)]]; D$varbeta <- m[[paste0("se", sfx)]]^2 }
  D
}
COLOC_PAIRS <- list(c("eqtl", "hba1c"), c("hba1c", "htn_ukb"), c("hba1c", "sbp_ukb"), c("hba1c", "dbp_ukb"),
                    c("hba1c", "htn_fg"), c("eqtl", "htn_ukb"), c("eqtl", "sbp_ukb"), c("eqtl", "dbp_ukb"), c("eqtl", "htn_fg"))
COLOC_PAIRS <- Filter(function(p) all(p %in% names(REG)), COLOC_PAIRS)

coloc_abf_tab <- list(); coloc_sens_tab <- list(); coloc_susie_tab <- list(); coloc_region_data <- list()
for (fl in COLOC_FLANKS) {
  from <- GENE_START - fl; to <- GENE_END + fl; wlab <- sprintf("+/-%d kb", fl / 1000)
  message("  window ", wlab)
  regw <- lapply(REG, function(d) d[position >= from & position <= to])
  coloc_region_data[[wlab]] <- regw
  for (pr in COLOC_PAIRS) {
    m <- harm_pair(regw[[pr[1]]], regw[[pr[2]]]); if (nrow(m) < 50) next
    D1 <- coloc_ds(m, ".1", pr[1]); D2 <- coloc_ds(m, ".2", pr[2])
    r <- suppressMessages(coloc.abf(D1, D2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5))
    s <- r$summary; res <- as.data.table(r$results)[order(-SNP.PP.H4)]
    res[, cum := cumsum(SNP.PP.H4)]; cs <- res[seq_len(which(cum >= 0.95)[1]), snp]
    coloc_abf_tab[[length(coloc_abf_tab) + 1]] <- data.table(window = wlab, trait1 = COLOC_LABELS[[pr[1]]], trait2 = COLOC_LABELS[[pr[2]]],
      nsnps = s[["nsnps"]], PP.H0 = s[["PP.H0.abf"]], PP.H1 = s[["PP.H1.abf"]], PP.H2 = s[["PP.H2.abf"]],
      PP.H3 = s[["PP.H3.abf"]], PP.H4 = s[["PP.H4.abf"]], top_snp = res$snp[1], top_snp_PP = res$SNP.PP.H4[1],
      cs95_size = length(cs), instruments_in_cs95 = paste(intersect(cs, INSTRUMENTS), collapse = ";"))
    for (p12 in c(1e-6, 5e-6, 1e-5, 5e-5, 1e-4)) {
      ss <- suppressMessages(coloc.abf(D1, D2, p1 = 1e-4, p2 = 1e-4, p12 = p12))$summary
      coloc_sens_tab[[length(coloc_sens_tab) + 1]] <- data.table(window = wlab, pair = paste(COLOC_LABELS[[pr[1]]], "vs", COLOC_LABELS[[pr[2]]]),
        p12 = p12, PP.H3 = ss[["PP.H3.abf"]], PP.H4 = ss[["PP.H4.abf"]])
    }
  }
  # --- SuSiE: one LD matrix per window (top 300 SNPs by min P across traits) ---
  if (RUN_SUSIE) {
    common <- Reduce(intersect, lapply(regw, `[[`, "rsid"))
    minp <- rbindlist(lapply(regw, function(d) d[rsid %in% common, .(rsid, p)]))[, .(p = min(p)), by = rsid][order(p)]
    snps <- head(minp$rsid, 300)
    ld <- tryCatch(ld_fetch(snps), error = function(e) { message("   LD failed: ", conditionMessage(e)); NULL })
    if (!is.null(ld)) {
      nm <- do.call(rbind, strsplit(rownames(ld), "_")); dimnames(ld) <- list(nm[, 1], nm[, 1])
      al <- data.table(rsid = nm[, 1], a1 = nm[, 2], a2 = nm[, 3])
      fits <- list()
      for (k in names(regw)) {
        d <- merge(regw[[k]], al, by = "rsid")
        d <- d[(ea == a1 & nea == a2) | (ea == a2 & nea == a1)]
        d[ea == a2, beta := -beta]
        d <- merge(d, MAF_REF, by = "rsid"); d <- d[maf > 0.01]; setorder(d, position)
        D <- list(snp = d$rsid, position = d$position, beta = d$beta, varbeta = d$se^2, MAF = d$maf,
                  N = N_REG[[k]], type = COLOC_TYPES[[k]], LD = ld[d$rsid, d$rsid])
        if (D$type == "cc") D$s <- COLOC_S[[k]]
        fits[[k]] <- tryCatch(suppressWarnings(runsusie(D)), error = function(e) NULL)
      }
      for (pr in COLOC_PAIRS) {
        f1 <- fits[[pr[1]]]; f2 <- fits[[pr[2]]]
        n1 <- if (is.null(f1$sets$cs)) 0 else length(f1$sets$cs); n2 <- if (is.null(f2$sets$cs)) 0 else length(f2$sets$cs)
        row <- data.table(window = wlab, trait1 = COLOC_LABELS[[pr[1]]], trait2 = COLOC_LABELS[[pr[2]]], ld_snps = length(snps),
                          credible_sets_trait1 = n1, credible_sets_trait2 = n2)
        if (n1 > 0 && n2 > 0) {
          cs <- tryCatch(as.data.table(coloc.susie(f1, f2)$summary), error = function(e) NULL)
          if (!is.null(cs) && nrow(cs)) {
            best <- cs[which.max(PP.H4.abf)]
            row[, `:=`(n_cs_pairs = nrow(cs), max_PP.H4 = best$PP.H4.abf, PP.H3_at_max = best$PP.H3.abf,
                       hit1 = best$hit1, hit2 = best$hit2)]
          }
        } else row[, note := "No credible set in >=1 trait (no independent signal detected); rely on coloc.abf"]
        coloc_susie_tab[[length(coloc_susie_tab) + 1]] <- row
      }
    }
  }
}
coloc_abf_tab <- rbindlist(coloc_abf_tab); coloc_sens_tab <- rbindlist(coloc_sens_tab)
coloc_susie_tab <- rbindlist(coloc_susie_tab, fill = TRUE)
print(coloc_abf_tab[, .(window, trait1, trait2, PP.H3 = signif(PP.H3, 3), PP.H4 = signif(PP.H4, 3), top_snp)])

# Instrument direction vs SLC5A2 expression (inhibition predicts: HbA1c-lowering allele -> LOWER expression)
dir_tab <- NULL
if ("eqtl" %in% names(REG)) {
  e <- REG$eqtl[rsid %in% instr_tab$SNP, .(SNP = rsid, ea_e = ea, nea_e = nea, b_eqtl = beta, se_eqtl = se, p_eqtl = p)]
  dir_tab <- merge(instr_tab[, .(SNP, effect_allele, other_allele, beta_HbA1c_lowering_SD, se)], e, by = "SNP")
  dir_tab[effect_allele == nea_e & other_allele == ea_e, b_eqtl := -b_eqtl]
  dir_tab <- dir_tab[, .(SNP, effect_allele, beta_HbA1c_lowering_SD, se_HbA1c = se, beta_SLC5A2_expression = b_eqtl,
                         se_eqtl, p_eqtl, HbA1c_lowering_allele_expression = fifelse(sign(beta_HbA1c_lowering_SD) == sign(b_eqtl), "higher SLC5A2", "lower SLC5A2"))]
  print(dir_tab[, .N, by = HbA1c_lowering_allele_expression])
}

## ===========================================================================
## 9. FIGURES
## ===========================================================================
message("\n== 9. Figures ==")
KEY_ORDER <- c(names(OUTCOMES), names(REPL_BP), "htn_fg_local")
lab_of <- function(k) { c <- cfgs[[k]]; sprintf("%s\n%s", c$trait, c$source) }

# ---- Figure A: main forest plot -------------------------------------------------
show_methods <- names(METHOD_COLS)
fp <- main_tab[method %in% show_methods]
fp[, method := factor(method, levels = rev(show_methods))]
fp[, panel := fifelse(beta_scale == "log-odds", "Binary outcomes", "Blood pressure")]
fp[, row := factor(sapply(outcome_key, lab_of), levels = rev(unique(sapply(intersect(KEY_ORDER, outcome_key), lab_of))))]
forest_panel <- function(d, binary) {
  d <- copy(d); rows <- levels(droplevels(d$row)); meth <- intersect(show_methods, unique(as.character(d$method)))
  d[, y := match(as.character(row), rows) + (match(as.character(method), meth) - (length(meth) + 1) / 2) * (0.8 / length(meth))]
  g <- ggplot(d, aes(x = est, y = y, colour = method, shape = method)) +
    geom_vline(xintercept = if (binary) 1 else 0, linetype = 2, linewidth = 0.3, colour = "grey40") +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.45, orientation = "y") +
    geom_point(size = 1.9, fill = "white") +
    scale_y_continuous(breaks = seq_along(rows), labels = rows, expand = expansion(add = 0.5)) +
    scale_colour_manual(values = METHOD_COLS, breaks = show_methods, name = NULL) +
    scale_shape_manual(values = METHOD_SHAPES, breaks = show_methods, name = NULL) +
    labs(x = if (binary) "Odds ratio (95% CI)\nper 1-SD lower HbA1c" else "SD change (95% CI)\nper 1-SD lower HbA1c",
         y = NULL, title = unique(d$panel)) + theme_pub() + guides(colour = guide_legend(nrow = 2))
  if (binary) g <- g + scale_x_log10()
  g
}
figA <- NULL
if (nrow(fp[panel == "Binary outcomes"]) && nrow(fp[panel != "Binary outcomes"])) {
  figA <- forest_panel(fp[panel == "Binary outcomes"], TRUE) + forest_panel(fp[panel != "Binary outcomes"], FALSE) +
    plot_layout(guides = "collect", ncol = 2) + plot_annotation(tag_levels = "A") & theme(legend.position = "bottom")
} else if (nrow(fp)) figA <- forest_panel(fp, all(fp$beta_scale == "log-odds"))
if (!is.null(figA)) save_fig(figA, "Figure2_MR_forest_all_methods", 183, 45 + 32 * max(fp[, uniqueN(row), by = panel]$V1))

# ---- Figure B: scatter plots (one panel per outcome) ------------------------------
scatter_one <- function(r) {
  d <- as.data.table(r$dat); s <- sign(d$beta.exposure)
  d[, `:=`(bx = abs(beta.exposure), by = beta.outcome * s)]
  m <- r$mr
  lines <- data.table(method = c("IVW (random effects)", "MR-Egger", "Weighted median", "Weighted mode"),
    slope = c(m[method == "Inverse variance weighted", b], m[method == "MR Egger", b], m[method == "Weighted median", b], m[method == "Weighted mode", b]),
    intercept = c(0, r$pleio$egger_intercept, 0, 0))
  lt <- c("IVW (random effects)" = "solid", "MR-Egger" = "dashed", "Weighted median" = "dotdash", "Weighted mode" = "dotted")
  ggplot(d, aes(bx, by)) +
    geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey60") +
    geom_errorbar(aes(ymin = by - 1.96 * se.outcome, ymax = by + 1.96 * se.outcome), width = 0, colour = "grey55", linewidth = 0.3) +
    geom_errorbar(aes(xmin = bx - 1.96 * se.exposure, xmax = bx + 1.96 * se.exposure), width = 0, orientation = "y", colour = "grey55", linewidth = 0.3) +
    geom_point(size = 1.8, colour = "grey20") +
    geom_abline(data = lines, aes(slope = slope, intercept = intercept, colour = method, linetype = method), linewidth = 0.7) +
    scale_colour_manual(values = METHOD_COLS[names(lt)], name = NULL) + scale_linetype_manual(values = lt, name = NULL) +
    labs(x = "SNP effect on HbA1c lowering (SD)",
         y = paste0("SNP effect on ", r$cfg$trait, ifelse(r$cfg$type == "binary", " (log-odds)", " (SD)")),
         title = paste0(r$cfg$trait, "\n", r$cfg$source)) + theme_pub()
}
figB <- wrap_plots(lapply(RES, scatter_one), ncol = 2, guides = "collect") + plot_annotation(tag_levels = "A") & theme(legend.position = "bottom")
save_fig(figB, "Figure3_MR_scatter", 183, 70 * ceiling(length(RES) / 2) + 15)

# ---- Figure C: leave-one-out ------------------------------------------------------
loo_one <- function(r) {
  d <- r$loo[!grepl("^All", SNP)]; full <- r$loo[grepl("^All", SNP)]
  d[, SNP := factor(SNP, levels = d[order(b), SNP])]
  bin <- r$cfg$type == "binary"; tr <- if (bin) exp else identity
  ggplot(d, aes(x = tr(b), y = SNP)) +
    annotate("rect", xmin = tr(ci_lo(full$b, full$se)), xmax = tr(ci_hi(full$b, full$se)), ymin = -Inf, ymax = Inf, fill = PAL[["blue"]], alpha = 0.12) +
    geom_vline(xintercept = tr(full$b), colour = PAL[["blue"]], linewidth = 0.5) +
    geom_vline(xintercept = if (bin) 1 else 0, linetype = 2, colour = "grey40", linewidth = 0.3) +
    geom_errorbar(aes(xmin = tr(ci_lo(b, se)), xmax = tr(ci_hi(b, se))), width = 0, orientation = "y", linewidth = 0.4, colour = "grey30") +
    geom_point(size = 1.6, colour = PAL[["blue"]]) +
    labs(x = if (bin) "OR per 1-SD lower HbA1c\n(SNP removed)" else "SD per 1-SD lower HbA1c\n(SNP removed)", y = NULL,
         title = paste0(r$cfg$trait, "\n", r$cfg$source)) + theme_pub(8)
}
figC <- wrap_plots(lapply(RES, loo_one), ncol = 2) + plot_annotation(tag_levels = "A")
save_fig(figC, "Figure4_leave_one_out", 183, 75 * ceiling(length(RES) / 2))

# ---- Figure S: funnel + single-SNP -----------------------------------------------
funnel_one <- function(r) {
  d <- r$single[!grepl("^All", SNP)]; ivw <- r$mr[method == "Inverse variance weighted", b]
  ggplot(d, aes(b, 1 / se)) + geom_vline(xintercept = ivw, colour = PAL[["blue"]], linewidth = 0.5) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey40", linewidth = 0.3) +
    geom_point(size = 1.8, colour = PAL[["orange"]]) +
    labs(x = "Wald ratio estimate", y = "Precision (1/SE)", title = paste0(r$cfg$trait, "\n", r$cfg$source)) + theme_pub(8)
}
save_fig(wrap_plots(lapply(RES, funnel_one), ncol = 3) + plot_annotation(tag_levels = "A"), "FigureS1_funnel", 183, 55 * ceiling(length(RES) / 3))
single_one <- function(r) {
  d <- r$single[!grepl("^All", SNP)]; d[, SNP := factor(SNP, levels = d[order(b), SNP])]
  ggplot(d, aes(b, SNP)) + geom_vline(xintercept = 0, linetype = 2, colour = "grey40", linewidth = 0.3) +
    geom_errorbar(aes(xmin = ci_lo(b, se), xmax = ci_hi(b, se)), width = 0, orientation = "y", linewidth = 0.4, colour = "grey30") +
    geom_point(size = 1.6, colour = PAL[["violet"]]) +
    labs(x = "Wald ratio (per 1-SD lower HbA1c)", y = NULL, title = paste0(r$cfg$trait, "\n", r$cfg$source)) + theme_pub(8)
}
save_fig(wrap_plots(lapply(RES, single_one), ncol = 2) + plot_annotation(tag_levels = "A"), "FigureS2_single_SNP", 183, 75 * ceiling(length(RES) / 2))

# ---- Figure D: colocalization ------------------------------------------------------
if (nrow(coloc_abf_tab)) {
  hc <- melt(coloc_abf_tab, id.vars = c("window", "trait1", "trait2"), measure.vars = paste0("PP.H", 0:4), variable.name = "H", value.name = "PP")
  hc[, pair := paste(trait1, "vs", trait2)]
  pair_order <- unique(sapply(COLOC_PAIRS, function(p) paste(COLOC_LABELS[[p[1]]], "vs", COLOC_LABELS[[p[2]]])))
  hc[, pair := factor(pair, levels = rev(pair_order))]
  hc[, window := factor(window, levels = sprintf("+/-%d kb", sort(COLOC_FLANKS, decreasing = TRUE) / 1000))]
  hc[, H := factor(H, levels = paste0("PP.H", 0:4), labels = c("H0: no signal", "H1: trait 1 only", "H2: trait 2 only", "H3: distinct variants", "H4: shared variant"))]
  hcols <- c("H0: no signal" = "#d9d9d9", "H1: trait 1 only" = PAL[["aqua"]], "H2: trait 2 only" = PAL[["yellow"]],
             "H3: distinct variants" = PAL[["orange"]], "H4: shared variant" = PAL[["blue"]])
  figD1 <- ggplot(hc, aes(x = PP, y = pair, fill = H)) + geom_col(width = 0.7, colour = "white", linewidth = 0.3) +
    facet_wrap(~window) + scale_fill_manual(values = hcols, name = NULL) +
    scale_x_continuous(expand = c(0, 0), breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    labs(x = "Posterior probability (coloc.abf)", y = NULL) + theme_pub(8) +
    theme(panel.spacing.x = unit(6, "mm")) + guides(fill = guide_legend(nrow = 2))
  save_fig(figD1, "Figure5_coloc_posteriors", 183, 100)

  rw <- coloc_region_data[["+/-100 kb"]]
  if (!is.null(rw)) {
    rp <- rbindlist(lapply(names(rw), function(k) rw[[k]][, .(pos = position / 1e6, logp = -log10(p), rsid, trait = COLOC_LABELS[[k]])]))
    rp[, trait := factor(trait, levels = COLOC_LABELS[names(rw)])]
    rp[, instrument := rsid %in% INSTRUMENTS]
    figD2 <- ggplot(rp, aes(pos, logp)) +
      annotate("rect", xmin = GENE_START / 1e6, xmax = GENE_END / 1e6, ymin = -Inf, ymax = Inf, fill = PAL[["blue"]], alpha = 0.12) +
      geom_point(data = rp[instrument == FALSE], colour = "grey65", size = 0.6) +
      geom_point(data = rp[instrument == TRUE], colour = PAL[["red"]], size = 1.6) +
      geom_hline(yintercept = -log10(5e-8), linetype = 3, linewidth = 0.25, colour = "grey30") +
      facet_wrap(~trait, ncol = 1, scales = "free_y", strip.position = "top") +
      labs(x = sprintf("Chromosome %d position (Mb, GRCh37)", COLOC_CHR), y = expression(-log[10](italic(P))),
           caption = "Red: MR instruments; shaded: SLC5A2; dotted: P = 5e-8. rs8050500 excluded (QC).") + theme_pub(8)
    save_fig(figD2, "FigureS3_regional_association_100kb", 140, 200)
  }
}
if (!is.null(dir_tab)) {
  figE <- ggplot(dir_tab, aes(beta_HbA1c_lowering_SD, beta_SLC5A2_expression)) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50") + geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey50") +
    geom_errorbar(aes(ymin = beta_SLC5A2_expression - 1.96 * se_eqtl, ymax = beta_SLC5A2_expression + 1.96 * se_eqtl), width = 0, colour = "grey60") +
    geom_point(size = 2, colour = PAL[["blue"]]) + geom_text_repel(aes(label = SNP), size = 2.3, colour = "grey25", max.overlaps = 20) +
    labs(x = "SNP effect on HbA1c lowering (SD)", y = "SNP effect on SLC5A2 expression, whole blood (eQTLGen)",
         caption = "SGLT2 inhibition predicts points in the lower-right quadrant (lower HbA1c with lower expression).") + theme_pub(8)
  save_fig(figE, "FigureS4_instrument_eQTL_direction", 120, 100)
}

## ===========================================================================
## 10. SUPPLEMENTARY TABLES (Excel + Word) and manuscript numbers
## ===========================================================================
message("\n== 10. Supplementary files ==")
SUPP <- list(
  S1  = list(t = "Instrumental variables (SLC5A2 cis-variants), oriented to HbA1c lowering", d = instr_tab),
  S2  = list(t = "Data sources, sample sizes, units and conversions (unit audit)", d = unit_tab),
  S3  = list(t = "Harmonised SNP-exposure and SNP-outcome associations", d = harm_tab),
  S4  = list(t = "Instruments used per outcome (after harmonisation)", d = dropped_tab),
  S5  = list(t = "Mendelian randomization estimates, all methods (incl. LD-corrected and clumped)", d = main_tab),
  S6  = list(t = "Heterogeneity (Cochran's Q) and instrument precision (I2_GX)", d = het_tab),
  S7  = list(t = "Horizontal pleiotropy: MR-Egger intercept and MR-PRESSO", d = pleio_tab),
  S8  = list(t = "Steiger directionality test", d = steiger_tab),
  S9  = list(t = "Leave-one-out analysis (IVW)", d = loo_tab),
  S10 = list(t = "Single-SNP (Wald ratio) estimates", d = single_tab),
  S11 = list(t = "Colocalization (coloc.abf), +/-500 kb and +/-100 kb", d = coloc_abf_tab),
  S12 = list(t = "Colocalization prior (p12) sensitivity", d = coloc_sens_tab),
  S13 = list(t = "Colocalization allowing multiple causal variants (coloc.susie, 1000G EUR LD)", d = coloc_susie_tab),
  S14 = list(t = "Instrument direction: HbA1c lowering vs SLC5A2 expression (eQTLGen)", d = dir_tab),
  S15 = list(t = "Cross-check: reproduction of the original analysis vs corrected analysis", d = orig),
  S16 = list(t = "Cross-check: manual estimators vs TwoSampleMR and leave-one-out bracketing", d = manual_tab),
  S17 = list(t = "Pairwise LD (r, 1000G EUR) among instruments, aligned to effect alleles",
             d = if (!is.null(LD_R)) as.data.table(round(LD_R, 3), keep.rownames = "SNP") else NULL))
SUPP <- Filter(function(x) !is.null(x$d) && nrow(x$d) > 0, SUPP)

wb <- createWorkbook()
hs <- createStyle(textDecoration = "bold", fgFill = "#E8EEF7", border = "bottom")
ts <- createStyle(textDecoration = "bold", fontSize = 12)
addWorksheet(wb, "README")
readme <- data.table(Table = paste0("Supplementary Table ", names(SUPP)), Title = sapply(SUPP, `[[`, "t"))
writeData(wb, "README", "Supplementary tables - SGLT2 (SLC5A2) drug-target MR re-analysis", startRow = 1)
addStyle(wb, "README", ts, rows = 1, cols = 1)
writeData(wb, "README", data.table(Note = c(
  "Exposure: genetically proxied HbA1c lowering via SLC5A2 cis-variants; all estimates per 1-SD LOWER HbA1c.",
  sprintf("1 SD HbA1c is approximately %.1f mmol/mol (verify in your UK Biobank sample).", HBA1C_SD_MMOLMOL),
  "Binary outcomes: odds ratios. UK Biobank hypertension betas (BOLT-LMM, 0/1 scale) converted to log-odds by beta/[s(1-s)].",
  "SBP/DBP (UK Biobank, MRC-IEU pipeline) are in SD units; mmHg values are approximate (beta x outcome SD).",
  "Discovery outcomes share UK Biobank participants with the exposure (complete sample overlap); FinnGen has none.",
  sprintf("Bonferroni threshold for 3 primary outcomes: P < %.4f.", ALPHA_BONF))), startRow = 3)
writeData(wb, "README", readme, startRow = 11, headerStyle = hs)
setColWidths(wb, "README", cols = 1:2, widths = c(28, 110))
for (nm in names(SUPP)) {
  sh <- paste0("Table_", nm); addWorksheet(wb, sh)
  writeData(wb, sh, paste0("Supplementary Table ", nm, ". ", SUPP[[nm]]$t), startRow = 1); addStyle(wb, sh, ts, rows = 1, cols = 1)
  writeData(wb, sh, SUPP[[nm]]$d, startRow = 3, headerStyle = hs)
  freezePane(wb, sh, firstActiveRow = 4); setColWidths(wb, sh, cols = seq_len(ncol(SUPP[[nm]]$d)), widths = "auto")
}
saveWorkbook(wb, file.path(OUT, "tables", "Supplementary_Tables_SGLT2_MR.xlsx"), overwrite = TRUE)
message("  saved Supplementary_Tables_SGLT2_MR.xlsx")

# Word version (rounded, for the journal's supplementary file)
if (requireNamespace("officer", quietly = TRUE) && requireNamespace("flextable", quietly = TRUE)) {
  round_dt <- function(d) { d <- copy(as.data.table(d)); for (c in names(d)) if (is.numeric(d[[c]]))
    set(d, j = c, value = ifelse(abs(d[[c]]) < 1e-3 & d[[c]] != 0, signif(d[[c]], 3), round(d[[c]], 4))); d }
  doc <- officer::read_docx()
  doc <- officer::body_add_par(doc, "Supplementary File 1 - SGLT2 (SLC5A2) drug-target Mendelian randomization", style = "heading 1")
  for (nm in setdiff(names(SUPP), "S17")) {
    doc <- officer::body_add_par(doc, paste0("Supplementary Table ", nm, ". ", SUPP[[nm]]$t), style = "heading 2")
    ft <- flextable::flextable(round_dt(SUPP[[nm]]$d))
    ft <- flextable::fontsize(ft, size = 7, part = "all"); ft <- flextable::autofit(ft)
    doc <- flextable::body_add_flextable(doc, ft); doc <- officer::body_add_break(doc)
  }
  figs <- list.files(file.path(OUT, "figures"), pattern = "^FigureS.*\\.png$", full.names = TRUE)
  for (f in figs) {
    doc <- officer::body_add_par(doc, sub("\\.png$", "", basename(f)), style = "heading 2")
    wh <- FIG_SIZES[[sub("\\.png$", "", basename(f))]]
    doc <- officer::body_add_img(doc, f, width = 6.5, height = 6.5 * wh[2] / wh[1])
  }
  print(doc, target = file.path(OUT, "tables", "Supplementary_File_1_SGLT2_MR.docx"))
  message("  saved Supplementary_File_1_SGLT2_MR.docx")
}

# Manuscript-ready sentences
txt <- c("MANUSCRIPT NUMBERS (auto-generated; per 1-SD genetically proxied HbA1c lowering via SLC5A2)", "")
for (k in intersect(KEY_ORDER, main_tab$outcome_key)) {
  r <- main_tab[outcome_key == k & method == "IVW (random effects)"]; cfg <- cfgs[[k]]
  ld <- main_tab[outcome_key == k & method == "IVW (LD-corrected)"]; cl <- main_tab[outcome_key == k & method == "IVW (clumped r2<0.1)"]
  one <- function(x) if (nrow(x)) sprintf("%.3f (95%% CI %.3f-%.3f), P = %s, %d SNPs", x$est, x$lo, x$hi, fmt_p(x$pval), x$nsnp) else "not available"
  txt <- c(txt, sprintf("[%s] %s - %s | %s", cfg$role, cfg$trait, cfg$source, r$scale),
           paste0("   IVW: ", one(r), ifelse(!is.na(r$approx_mmHg), paste0("; approx. mmHg ", r$approx_mmHg), "")),
           paste0("   LD-corrected IVW: ", one(ld)), paste0("   Clumped (r2<0.1) IVW: ", one(cl)), "")
}
writeLines(txt, file.path(OUT, "Manuscript_numbers.txt")); cat(txt, sep = "\n")
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
message("\nDONE. All outputs in ./", OUT)


###############################################################################
#  ADD-ON to SGLT2_MR_full_reanalysis.R
#  A. Expression-anchored drug-target MR: SLC5A2 cis-eQTLs (eQTLGen, whole blood)
#     as instruments, oriented to LOWER SLC5A2 expression (= inhibition-like).
#     Tests the hypothesis raised by colocalisation: does higher SLC5A2
#     expression go with higher BP (so lower expression -> lower BP)?
#  B. Kidney eQTL check: look up the 14 HbA1c instruments (+ the eQTLGen lead
#     variant) in GTEx v8 Kidney Cortex and Whole Blood via the GTEx API, aligned
#     to the HbA1c-lowering allele.
#
#  HOW TO RUN: in the SAME R session, after the main script has finished:
#      source("SGLT2_MR_addon_expression_kidney.R")
#  Outputs are added to the same output folder, and new sheets S19-S22 are
#  appended to Supplementary_Tables_SGLT2_MR.xlsx.
###############################################################################

## ---------------------------------------------------------------------------
## 0. Checks and settings
## ---------------------------------------------------------------------------
needed <- c("cfgs", "get_outcome", "fill_cfg", "instr_tab", "ld_fetch", "save_fig", "theme_pub",
            "OUT", "PAL", "EXPOSURE_ID", "EXPOSURE_N", "SBP_SD_MMHG", "DBP_SD_MMHG", "HBA1C_SD_MMOLMOL")
missing_obj <- needed[!vapply(needed, exists, logical(1))]
if (length(missing_obj))
  stop("Run SGLT2_MR_full_reanalysis.R first in this R session. Missing: ", paste(missing_obj, collapse = ", "))
for (p in c("httr", "jsonlite")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(TwoSampleMR) })

if (!exists("REG")) REG <- readRDS(file.path(OUT, "intermediate", "coloc_regional_sumstats.rds"))
if (is.null(REG$eqtl) || !nrow(REG$eqtl)) stop("eQTLGen SLC5A2 regional data (REG$eqtl) not available.")

EXPR_P_MAIN   <- 5e-8    # primary eQTL instrument threshold
EXPR_P_LOOSE  <- 1e-5    # sensitivity threshold
EXPR_CLUMP_R2 <- 0.1     # clumping for independent instruments
EXPR_PRUNE_R2 <- 0.8     # pruning before correlated-instrument IVW
GTEX_TISSUES  <- c("Kidney_Cortex", "Whole_Blood")
set.seed(2026)

## ---------------------------------------------------------------------------
## 1. Helpers
## ---------------------------------------------------------------------------
ld_aligned <- function(snps, ea, oa) {
  ld <- tryCatch(ld_fetch(snps), error = function(e) { message("  LD failed: ", conditionMessage(e)); NULL })
  if (is.null(ld)) return(NULL)
  nm <- do.call(rbind, strsplit(rownames(ld), "_")); idx <- match(nm[, 1], snps)
  sgn <- ifelse(nm[, 2] == ea[idx] & nm[, 3] == oa[idx], 1,
                ifelse(nm[, 2] == oa[idx] & nm[, 3] == ea[idx], -1, NA))
  ok <- !is.na(sgn)
  R <- ld[ok, ok, drop = FALSE] * outer(sgn[ok], sgn[ok]); dimnames(R) <- list(nm[ok, 1], nm[ok, 1]); R
}
greedy_clump <- function(snps, p, R, r2) {
  inref <- snps[snps %in% rownames(R)]; o <- inref[order(p[match(inref, snps)])]; kept <- character()
  for (s in o) if (!length(kept) || max(R[s, kept]^2) < r2) kept <- c(kept, s)
  kept
}
smr_stat <- function(bx, sx, by, sy) {   # Zhu et al. 2016 SMR test (Wald ratio with SMR p-value)
  zx <- bx / sx; zy <- by / sy; T <- zx^2 * zy^2 / (zx^2 + zy^2); b <- by / bx
  list(b = b, se = abs(b) / sqrt(T), p = pchisq(T, 1, lower.tail = FALSE))
}

## ---------------------------------------------------------------------------
## 2. PART A - expression-anchored MR
## ---------------------------------------------------------------------------
message("\n== ADD-ON A: expression-anchored MR (SLC5A2 eQTLs, eQTLGen whole blood) ==")
eq <- copy(REG$eqtl)[order(p)]
eq[, n := ifelse(is.na(n), median(n, na.rm = TRUE), n)]
cand_loose <- eq[p < EXPR_P_LOOSE]
cand_main  <- eq[p < EXPR_P_MAIN]
message(sprintf("  cis-eQTL variants: P<%.0e = %d, P<%.0e = %d; lead %s (P = %.1e)",
                EXPR_P_MAIN, nrow(cand_main), EXPR_P_LOOSE, nrow(cand_loose), eq$rsid[1], eq$p[1]))

R_eq <- if (nrow(cand_loose) > 1) ld_aligned(cand_loose$rsid, cand_loose$ea, cand_loose$nea) else NULL
sets <- list(`Lead cis-eQTL (SMR)` = eq$rsid[1])
if (!is.null(R_eq)) {
  if (nrow(cand_main) > 0) sets[["Clumped r2<0.1, P<5e-8"]] <- greedy_clump(cand_main$rsid, cand_main$p, R_eq, EXPR_CLUMP_R2)
  sets[["Clumped r2<0.1, P<1e-5"]] <- greedy_clump(cand_loose$rsid, cand_loose$p, R_eq, EXPR_CLUMP_R2)
  corr_set <- greedy_clump(cand_main$rsid, cand_main$p, R_eq, EXPR_PRUNE_R2)
} else corr_set <- character()
all_snps <- unique(c(unlist(sets), corr_set))
message("  instrument sets: ", paste(sprintf("%s (%d)", names(sets), lengths(sets)), collapse = "; "),
        "; correlated-IVW set (r2<0.8): ", length(corr_set))

exp_expr <- format_data(as.data.frame(eq[rsid %in% all_snps]), type = "exposure", snp_col = "rsid", beta_col = "beta",
                        se_col = "se", eaf_col = "eaf", effect_allele_col = "ea", other_allele_col = "nea",
                        pval_col = "p", samplesize_col = "n")
exp_expr$beta.exposure <- -exp_expr$beta.exposure        # per 1-SD LOWER SLC5A2 expression (inhibition-like)
exp_expr$id.exposure <- "slc5a2_expr_lower"; exp_expr$exposure <- "Lower SLC5A2 expression (eQTLGen)"

hb_cfg <- fill_cfg("hba1c_out", list(id = EXPOSURE_ID, trait = "HbA1c", source = "UK Biobank (Neale lab)",
                                     type = "continuous", scale = "SD", n = EXPOSURE_N, sd_raw = HBA1C_SD_MMOLMOL,
                                     role = "Instrument check", ukb_overlap = "None (eQTLGen)"))
out_cfgs <- c(cfgs, list(hba1c_out = hb_cfg))

expr_res <- list(); expr_harm <- list()
for (k in names(out_cfgs)) {
  cfg <- out_cfgs[[k]]; message("  -> outcome ", k)
  out <- get_outcome(cfg, all_snps); if (is.null(out)) { message("     no data"); next }
  d_all <- harmonise_data(exp_expr, out, action = 2); d_all <- d_all[d_all$mr_keep, ]
  if (!nrow(d_all)) next
  expr_harm[[k]] <- as.data.table(d_all)[, .(outcome_key = k, outcome = cfg$label, SNP, effect_allele = effect_allele.exposure,
                                             other_allele = other_allele.exposure, beta_lower_expression = beta.exposure, se_exposure = se.exposure,
                                             p_exposure = pval.exposure, beta_outcome = beta.outcome, se_outcome = se.outcome, p_outcome = pval.outcome)]
  row_base <- data.table(outcome_key = k, role = cfg$role, outcome = cfg$trait, source = cfg$source,
                         beta_scale = ifelse(cfg$type == "binary", "log-odds", cfg$scale))
  for (sn in names(sets)) {
    d <- d_all[d_all$SNP %in% sets[[sn]], ]; if (!nrow(d)) next
    if (nrow(d) == 1) {
      s <- smr_stat(d$beta.exposure, d$se.exposure, d$beta.outcome, d$se.outcome)
      expr_res[[length(expr_res) + 1]] <- cbind(row_base, data.table(instrument_set = sn, method = "Wald ratio (SMR test)",
                                                                     nsnp = 1, snps = d$SNP, b = s$b, se = s$se, pval = s$p, Q_pval = NA_real_))
    } else {
      m <- as.data.table(mr(d, method_list = c("mr_ivw", if (nrow(d) >= 3) "mr_weighted_median")))
      h <- if (nrow(d) >= 3) as.data.table(mr_heterogeneity(d, method_list = "mr_ivw")) else NULL
      for (i in seq_len(nrow(m)))
        expr_res[[length(expr_res) + 1]] <- cbind(row_base, data.table(instrument_set = sn,
                                                                       method = ifelse(m$method[i] == "Inverse variance weighted", "IVW", m$method[i]), nsnp = m$nsnp[i],
                                                                       snps = paste(d$SNP, collapse = ";"), b = m$b[i], se = m$se[i], pval = m$pval[i],
                                                                       Q_pval = if (!is.null(h) && m$method[i] == "Inverse variance weighted") h$Q_pval[1] else NA_real_))
    }
  }
  if (length(corr_set) >= 2 && !is.null(R_eq)) {
    d <- as.data.table(d_all)[SNP %in% corr_set & SNP %in% rownames(R_eq)]
    if (nrow(d) >= 2) {
      inp <- MendelianRandomization::mr_input(bx = d$beta.exposure, bxse = d$se.exposure, by = d$beta.outcome,
                                              byse = d$se.outcome, correlation = R_eq[d$SNP, d$SNP, drop = FALSE], snps = d$SNP)
      fit <- tryCatch(MendelianRandomization::mr_ivw(inp, correl = TRUE), error = function(e) NULL)
      if (!is.null(fit)) expr_res[[length(expr_res) + 1]] <- cbind(row_base, data.table(
        instrument_set = "LD-corrected, P<5e-8 (r2<0.8)", method = "IVW (correlated)", nsnp = nrow(d),
        snps = paste(d$SNP, collapse = ";"), b = fit@Estimate, se = fit@StdError, pval = fit@Pvalue, Q_pval = NA_real_))
    }
  }
}
expr_res <- rbindlist(expr_res, fill = TRUE); expr_harm <- rbindlist(expr_harm, fill = TRUE)
if (!nrow(expr_res)) stop("Expression-anchored MR produced no estimates - check REG$eqtl and outcome access.")
expr_res[, `:=`(est = ifelse(beta_scale == "log-odds", exp(b), b),
                lo  = ifelse(beta_scale == "log-odds", exp(b - 1.96 * se), b - 1.96 * se),
                hi  = ifelse(beta_scale == "log-odds", exp(b + 1.96 * se), b + 1.96 * se),
                scale = ifelse(beta_scale == "log-odds", "OR per 1-SD lower SLC5A2 expression", "SD per 1-SD lower SLC5A2 expression"))]
sd_map <- c(sbp = SBP_SD_MMHG, dbp = DBP_SD_MMHG)
expr_res[, approx_mmHg := fifelse(grepl("^sbp", outcome_key), sprintf("%.2f (%.2f, %.2f)", b * sd_map["sbp"], (b - 1.96 * se) * sd_map["sbp"], (b + 1.96 * se) * sd_map["sbp"]),
                                  fifelse(grepl("^dbp", outcome_key), sprintf("%.2f (%.2f, %.2f)", b * sd_map["dbp"], (b - 1.96 * se) * sd_map["dbp"], (b + 1.96 * se) * sd_map["dbp"]), NA_character_))]
# Direction expected if SGLT2 inhibition lowers BP: b < 0 for BP / hypertension
expr_res[, consistent_with_BP_lowering := fifelse(outcome %in% c("Hypertension", "Systolic BP", "Diastolic BP"), b < 0, NA)]
print(expr_res[, .(outcome, source, instrument_set, method, nsnp, est = signif(est, 3), lo = signif(lo, 3), hi = signif(hi, 3), pval = signif(pval, 3))])

instr_expr_tab <- merge(eq[rsid %in% all_snps, .(SNP = rsid, position, ea, nea, eaf, beta_expression = beta, se, p,
                                                 F_statistic = (beta / se)^2)],
                        rbindlist(lapply(names(sets), function(s) data.table(SNP = sets[[s]], set = s)))[, .(sets = paste(set, collapse = "; ")), by = SNP],
                        by = "SNP", all.x = TRUE)[order(p)]
instr_expr_tab[SNP %in% corr_set, sets := paste(na.omit(c(sets, "LD-corrected set")), collapse = "; "), by = SNP]

## ---------------------------------------------------------------------------
## 3. PART B - kidney eQTL check (GTEx v8 API)
## ---------------------------------------------------------------------------
message("\n== ADD-ON B: GTEx v8 kidney cortex / whole blood eQTL lookup ==")
gtex_get <- function(path, query) {
  r <- tryCatch(httr::GET(paste0("https://gtexportal.org/api/v2/", path), query = query, httr::timeout(60)),
                error = function(e) NULL)
  if (is.null(r) || httr::status_code(r) != 200) return(NULL)
  tryCatch(jsonlite::fromJSON(httr::content(r, as = "text", encoding = "UTF-8"), simplifyVector = TRUE), error = function(e) NULL)
}
fld <- function(x, f) if (!is.null(x[[f]]) && length(x[[f]])) x[[f]][1] else NA

gtex_tab <- NULL; gtex_median <- NULL
gene <- gtex_get("reference/gene", list(geneId = "SLC5A2", gencodeVersion = "v26", genomeBuild = "GRCh38/hg38"))
gencode_id <- if (!is.null(gene$data) && NROW(gene$data)) gene$data$gencodeId[1] else NA
if (is.na(gencode_id)) {
  msg <- c("GTEx API not reachable from this computer (or its format changed).",
           "Manual alternative: https://gtexportal.org/home/gene/SLC5A2 -> 'eQTL Dashboard' ->",
           "enter the variants listed in Supplementary Table S1 and tissues Kidney_Cortex and Whole_Blood;",
           "record NES and P-value for each variant and align NES to the HbA1c-lowering allele (NES refers to the ALT allele).")
  writeLines(msg, file.path(OUT, "tables", "GTEx_manual_lookup_instructions.txt")); message(paste(msg, collapse = "\n"))
} else {
  message("  gencodeId: ", gencode_id)
  med <- gtex_get("expression/medianGeneExpression", list(gencodeId = gencode_id, datasetId = "gtex_v8"))
  if (!is.null(med$data) && NROW(med$data))
    gtex_median <- as.data.table(med$data)[, intersect(c("tissueSiteDetailId", "median", "unit"), names(med$data)), with = FALSE][order(-median)]
  lower_allele <- instr_tab[, .(SNP, lowering = ifelse(beta_HbA1c_lowering_SD > 0, effect_allele, other_allele))]
  look <- unique(c(instr_tab$SNP, eq$rsid[1]))
  rows <- list()
  for (rs in look) {
    v <- gtex_get("dataset/variant", list(snpId = rs, datasetId = "gtex_v8")); Sys.sleep(0.3)
    vid <- if (!is.null(v$data) && NROW(v$data)) v$data$variantId[1] else NA
    if (is.na(vid)) { rows[[length(rows) + 1]] <- data.table(SNP = rs, variantId = NA, tissue = GTEX_TISSUES, note = "variant not in GTEx"); next }
    parts <- strsplit(vid, "_")[[1]]; ref <- parts[3]; alt <- parts[4]
    for (ts in GTEX_TISSUES) {
      d <- gtex_get("association/dyneqtl", list(gencodeId = gencode_id, variantId = vid, tissueSiteDetailId = ts, datasetId = "gtex_v8"))
      Sys.sleep(0.3)
      rows[[length(rows) + 1]] <- data.table(SNP = rs, variantId = vid, ref = ref, alt = alt, tissue = ts,
                                             nes_alt = as.numeric(fld(d, "nes")), t_stat_alt = as.numeric(fld(d, "tStatistic")), pval = as.numeric(fld(d, "pValue")),
                                             maf = as.numeric(fld(d, "maf")), n_hom_ref = as.numeric(fld(d, "homoRefCount")), n_het = as.numeric(fld(d, "hetCount")),
                                             n_hom_alt = as.numeric(fld(d, "homoAltCount")), note = if (is.null(d)) "no response" else "")
    }
  }
  gtex_tab <- merge(rbindlist(rows, fill = TRUE), lower_allele, by = "SNP", all.x = TRUE)
  gtex_tab[, sign := fifelse(lowering == alt, 1, fifelse(lowering == ref, -1, NA_real_))]
  gtex_tab[, `:=`(nes_HbA1c_lowering_allele = nes_alt * sign, t_HbA1c_lowering_allele = t_stat_alt * sign)]
  gtex_tab[, HbA1c_lowering_allele_expression := fifelse(is.na(t_HbA1c_lowering_allele), NA_character_,
                                                         fifelse(t_HbA1c_lowering_allele > 0, "higher SLC5A2", "lower SLC5A2"))]
  print(gtex_tab[, .(SNP, tissue, nes_HbA1c_lowering_allele = signif(nes_HbA1c_lowering_allele, 3), pval = signif(pval, 3), HbA1c_lowering_allele_expression)])
  print(gtex_tab[!is.na(HbA1c_lowering_allele_expression), .N, by = .(tissue, HbA1c_lowering_allele_expression)])
}

## ---------------------------------------------------------------------------
## 4. Figures
## ---------------------------------------------------------------------------
message("\n== ADD-ON figures ==")
set_cols <- c("Lead cis-eQTL (SMR)" = PAL[["blue"]], "Clumped r2<0.1, P<5e-8" = PAL[["orange"]],
              "Clumped r2<0.1, P<1e-5" = PAL[["aqua"]], "LD-corrected, P<5e-8 (r2<0.8)" = PAL[["violet"]])
set_shapes <- c("Lead cis-eQTL (SMR)" = 16, "Clumped r2<0.1, P<5e-8" = 17, "Clumped r2<0.1, P<1e-5" = 18, "LD-corrected, P<5e-8 (r2<0.8)" = 15)
fpe <- expr_res[method %in% c("Wald ratio (SMR test)", "IVW", "IVW (correlated)")]
fpe[, row := paste0(outcome, "\n", source)]
forest_expr <- function(d, binary, ttl) {
  d <- copy(d); rows <- rev(unique(d$row)); sets_in <- intersect(names(set_cols), unique(d$instrument_set))
  d[, y := match(row, rows) + (match(instrument_set, sets_in) - (length(sets_in) + 1) / 2) * (0.8 / length(sets_in))]
  g <- ggplot(d, aes(est, y, colour = instrument_set, shape = instrument_set)) +
    geom_vline(xintercept = if (binary) 1 else 0, linetype = 2, colour = "grey40", linewidth = 0.3) +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.45, orientation = "y") + geom_point(size = 1.9) +
    scale_y_continuous(breaks = seq_along(rows), labels = rows, expand = expansion(add = 0.5)) +
    scale_colour_manual(values = set_cols, breaks = names(set_cols), name = NULL) + scale_shape_manual(values = set_shapes, breaks = names(set_cols), name = NULL) +
    labs(x = if (binary) "Odds ratio (95% CI) per 1-SD\nlower SLC5A2 expression" else "SD change (95% CI) per 1-SD\nlower SLC5A2 expression",
         y = NULL, title = ttl) + theme_pub() + guides(colour = guide_legend(nrow = 2))
  if (binary) g + scale_x_log10() else g
}
pb <- fpe[beta_scale == "log-odds"]; pc <- fpe[beta_scale != "log-odds"]
figX <- if (nrow(pb) && nrow(pc)) {
  forest_expr(pb, TRUE, "Binary outcomes") + forest_expr(pc, FALSE, "Continuous traits") +
    plot_layout(guides = "collect") + plot_annotation(tag_levels = "A") & theme(legend.position = "bottom")
} else forest_expr(fpe, all(fpe$beta_scale == "log-odds"), "Expression-anchored MR")
save_fig(figX, "Figure6_expression_anchored_MR", 183, 45 + 30 * max(uniqueN(pb$row), uniqueN(pc$row)))

if (!is.null(gtex_tab) && nrow(gtex_tab[!is.na(t_HbA1c_lowering_allele)])) {
  eqg <- if (exists("dir_tab") && !is.null(dir_tab)) dir_tab[, .(SNP, tissue = "Whole blood (eQTLGen)", z = beta_SLC5A2_expression / se_eqtl)] else NULL
  gz <- rbind(gtex_tab[!is.na(t_HbA1c_lowering_allele), .(SNP, tissue = paste0(sub("_", " ", tissue), " (GTEx v8)"), z = t_HbA1c_lowering_allele)], eqg)
  gz[, SNP := factor(SNP, levels = instr_tab[order(pos), SNP])]
  tcols <- setNames(c(PAL[["violet"]], PAL[["orange"]], PAL[["blue"]]), c("Kidney Cortex (GTEx v8)", "Whole Blood (GTEx v8)", "Whole blood (eQTLGen)"))
  figY <- ggplot(gz[!is.na(SNP)], aes(z, SNP, colour = tissue, shape = tissue)) +
    annotate("rect", xmin = -1.96, xmax = 1.96, ymin = -Inf, ymax = Inf, fill = "grey92") +
    geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.3) +
    geom_point(size = 2.2, position = position_dodge(width = 0.5)) +
    scale_colour_manual(values = tcols, name = NULL) + scale_shape_manual(values = c(15, 17, 16), name = NULL) +
    labs(x = "Association with SLC5A2 expression (z / t statistic)\nfor the HbA1c-lowering allele", y = NULL,
         caption = "Inhibition predicts negative values (HbA1c-lowering allele -> lower expression). Grey band: |z| < 1.96.") +
    theme_pub(8)
  save_fig(figY, "FigureS5_kidney_blood_eQTL_direction", 150, 120)
}

## ---------------------------------------------------------------------------
## 5. Tables: append S19-S22 to the supplementary workbook
## ---------------------------------------------------------------------------
message("\n== ADD-ON tables ==")
ADD <- list(
  S19 = list(t = "Expression-anchored instruments: SLC5A2 cis-eQTLs (eQTLGen whole blood) and instrument sets", d = instr_expr_tab),
  S20 = list(t = "Expression-anchored MR: per 1-SD LOWER SLC5A2 expression (inhibition-like) on BP, hypertension, type 2 diabetes and HbA1c", d = expr_res),
  S21 = list(t = "Kidney cortex and whole-blood eQTL look-up of the HbA1c instruments (GTEx v8), aligned to the HbA1c-lowering allele", d = gtex_tab),
  S22 = list(t = "SLC5A2 median expression across GTEx v8 tissues", d = gtex_median))
ADD <- Filter(function(x) !is.null(x$d) && nrow(x$d) > 0, ADD)
xlsx <- file.path(OUT, "tables", "Supplementary_Tables_SGLT2_MR.xlsx")
wb <- if (file.exists(xlsx)) openxlsx::loadWorkbook(xlsx) else openxlsx::createWorkbook()
hs <- openxlsx::createStyle(textDecoration = "bold", fgFill = "#E8EEF7", border = "bottom")
ts <- openxlsx::createStyle(textDecoration = "bold", fontSize = 12)
for (nm in names(ADD)) {
  sh <- paste0("Table_", nm)
  if (sh %in% names(wb)) openxlsx::removeWorksheet(wb, sh)
  openxlsx::addWorksheet(wb, sh)
  openxlsx::writeData(wb, sh, paste0("Supplementary Table ", nm, ". ", ADD[[nm]]$t), startRow = 1); openxlsx::addStyle(wb, sh, ts, rows = 1, cols = 1)
  openxlsx::writeData(wb, sh, ADD[[nm]]$d, startRow = 3, headerStyle = hs)
  openxlsx::freezePane(wb, sh, firstActiveRow = 4); openxlsx::setColWidths(wb, sh, cols = seq_len(ncol(ADD[[nm]]$d)), widths = "auto")
  fwrite(ADD[[nm]]$d, file.path(OUT, "tables", paste0("Supplementary_Table_", nm, ".csv")))
}
openxlsx::saveWorkbook(wb, xlsx, overwrite = TRUE)
message("  appended ", paste(names(ADD), collapse = ", "), " to ", basename(xlsx))

## ---------------------------------------------------------------------------
## 6. Manuscript-ready summary
## ---------------------------------------------------------------------------
txt <- c("ADD-ON RESULTS (auto-generated)", "",
         "A. Expression-anchored MR - per 1-SD LOWER SLC5A2 expression (whole blood, eQTLGen)",
         "   (If SGLT2 inhibition lowers BP, estimates for BP/hypertension should be < 0 / OR < 1.)")
for (k in unique(expr_res$outcome_key)) {
  x <- expr_res[outcome_key == k]
  txt <- c(txt, sprintf("  %s - %s", x$outcome[1], x$source[1]))
  for (i in seq_len(nrow(x))) txt <- c(txt, sprintf("     %-32s %-22s nSNP=%-3d %s %.3f (%.3f, %.3f), P = %s%s",
                                                    x$instrument_set[i], x$method[i], x$nsnp[i], ifelse(x$beta_scale[i] == "log-odds", "OR", "SD"), x$est[i], x$lo[i], x$hi[i],
                                                    formatC(x$pval[i], format = "e", digits = 2), ifelse(is.na(x$approx_mmHg[i]), "", paste0("; approx. mmHg ", x$approx_mmHg[i]))))
}
if (!is.null(gtex_tab)) {
  cnt <- gtex_tab[!is.na(HbA1c_lowering_allele_expression) & SNP %in% instr_tab$SNP, .N, by = .(tissue, HbA1c_lowering_allele_expression)]
  sig <- gtex_tab[pval < 0.05 & SNP %in% instr_tab$SNP, .N, by = tissue]
  txt <- c(txt, "", "B. GTEx v8 look-up of the 14 HbA1c instruments (aligned to HbA1c-lowering allele)",
           paste0("   ", capture.output(print(cnt))), paste0("   nominal P<0.05 per tissue: ", paste(sprintf("%s = %d", sig$tissue, sig$N), collapse = "; ")))
} else txt <- c(txt, "", "B. GTEx API not reachable - see tables/GTEx_manual_lookup_instructions.txt")
writeLines(txt, file.path(OUT, "Manuscript_numbers_addon.txt")); cat(txt, sep = "\n")
message("\nADD-ON DONE. New outputs: Figure6_expression_anchored_MR, FigureS5 (if GTEx reachable), Tables S19-S22, Manuscript_numbers_addon.txt")




###############################################################################
#  ADD-ON 2 to SGLT2_MR_full_reanalysis.R  (run AFTER the main script and,
#  ideally, after SGLT2_MR_addon_expression_kidney.R, in the SAME R session)
#
#  A. Variant-to-gene: do the HbA1c instruments and the blood SLC5A2 eQTL lead
#     (rs6565236) regulate NEIGHBOURING genes? eQTLGen look-up for every
#     protein-coding gene within +/-500 kb of SLC5A2, plus colocalisation of
#     each eQTL-bearing gene with HbA1c, SBP, DBP and hypertension (+/-100 kb).
#  B. Red-cell / glycaemic check: are the HbA1c instruments glycaemic or
#     erythrocytic? MR of HbA1c-lowering instruments on glucose and red-cell
#     traits, and a per-variant z-score heatmap across all traits.
#  C. (Supplementary) SGLT2 partner genes: expression-anchored MR of PDZK1IP1
#     (MAP17) and SLC9A3 (NHE3) on BP, hypertension and HbA1c.
#  D. (Supplementary) STRING protein-protein interaction network of SGLT2
#     (STRING image + publication-style network figure + partner table).
#
#  HOW TO RUN (same session, after the main script):
#      source("SGLT2_MR_addon2_gene_redcell_ppi.R")
#  Outputs: Figures S6-S10, Tables S23-S28 appended to the workbook,
#           Manuscript_numbers_addon2.txt
###############################################################################

## ---------------------------------------------------------------------------
## 0. Checks, packages, settings
## ---------------------------------------------------------------------------
needed <- c("cfgs", "get_outcome", "fill_cfg", "instr_tab", "ld_fetch", "save_fig", "theme_pub", "OUT", "PAL",
            "run_mr_block", "run_ld_aware", "harm_pair", "coloc_ds", "fetch_region", "clean_ss",
            "GENE_START", "GENE_END", "COLOC_CHR", "EXPOSURE_ID", "EXPOSURE_N", "RES")
missing_obj <- needed[!vapply(needed, exists, logical(1))]
if (length(missing_obj))
  stop("Run SGLT2_MR_full_reanalysis.R first in this R session. Missing: ", paste(missing_obj, collapse = ", "))
for (p in c("httr", "jsonlite")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(ggrepel); library(TwoSampleMR); library(coloc) })
if (!exists("REG")) REG <- readRDS(file.path(OUT, "intermediate", "coloc_regional_sumstats.rds"))
set.seed(2026)

# --- A settings ---
NEIGHBOUR_FLANK   <- 500000          # genes within +/-500 kb of SLC5A2
EQTL_LOOKUP_P     <- 1e-5            # gene carried forward to colocalisation if any look-up SNP reaches this
COLOC_WINDOW_A    <- 100000          # colocalisation window (+/-100 kb of SLC5A2), as in the main analysis
GENE_LIST_OVERRIDE <- NULL           # optional data.frame(gene_id, symbol) if Ensembl REST is unreachable

# --- B settings: UK Biobank (Neale lab, inverse-rank normalised) glycaemic and red-cell traits ---
RBC_TRAITS <- list(
  glucose = list(id = "ukb-d-30740_irnt", trait = "Glucose (random)"),
  hgb     = list(id = "ukb-d-30020_irnt", trait = "Haemoglobin concentration"),
  rbc     = list(id = "ukb-d-30010_irnt", trait = "Red blood cell count"),
  hct     = list(id = "ukb-d-30030_irnt", trait = "Haematocrit"),
  mcv     = list(id = "ukb-d-30040_irnt", trait = "Mean corpuscular volume"),
  mch     = list(id = "ukb-d-30050_irnt", trait = "Mean corpuscular haemoglobin"),
  rdw     = list(id = "ukb-d-30070_irnt", trait = "Red cell distribution width"),
  retic   = list(id = "ukb-d-30250_irnt", trait = "Reticulocyte count"))

# --- C settings: SGLT2 partner genes ---
PARTNERS <- c(PDZK1IP1 = "MAP17 (SGLT2 accessory subunit)", SLC9A3 = "NHE3 (Na+/H+ exchanger 3)")
PARTNER_OVERRIDE <- NULL             # optional list(SYMBOL = list(id=, chr=, start=, end=)) if Ensembl is unreachable
PARTNER_P <- 5e-8; PARTNER_CLUMP_R2 <- 0.1

# --- D settings: STRING ---
STRING_LIMIT <- 15; STRING_MIN_SCORE <- 400   # medium confidence

## ---------------------------------------------------------------------------
## 1. Helpers
## ---------------------------------------------------------------------------
ens_get <- function(path) {
  r <- tryCatch(httr::GET(paste0("https://grch37.rest.ensembl.org", path), httr::add_headers(`Content-Type` = "application/json"),
                          httr::timeout(60)), error = function(e) NULL)
  if (is.null(r) || httr::status_code(r) != 200) return(NULL)
  tryCatch(jsonlite::fromJSON(httr::content(r, as = "text", encoding = "UTF-8")), error = function(e) NULL)
}
safe_assoc <- function(variants, id) {
  a <- tryCatch(ieugwasr::associations(variants = variants, id = id, proxies = 0), error = function(e) NULL)
  if (is.null(a) || !NROW(a)) NULL else as.data.table(a)
}
ld_aligned2 <- function(snps, ea, oa) {
  ld <- tryCatch(ld_fetch(snps), error = function(e) { message("  LD failed: ", conditionMessage(e)); NULL })
  if (is.null(ld)) return(NULL)
  nm <- do.call(rbind, strsplit(rownames(ld), "_")); idx <- match(nm[, 1], snps)
  sgn <- ifelse(nm[, 2] == ea[idx] & nm[, 3] == oa[idx], 1, ifelse(nm[, 2] == oa[idx] & nm[, 3] == ea[idx], -1, NA))
  ok <- !is.na(sgn); R <- ld[ok, ok, drop = FALSE] * outer(sgn[ok], sgn[ok]); dimnames(R) <- list(nm[ok, 1], nm[ok, 1]); R
}
greedy_clump2 <- function(snps, p, R, r2) {
  inref <- snps[snps %in% rownames(R)]; o <- inref[order(p[match(inref, snps)])]; kept <- character()
  for (s in o) if (!length(kept) || max(R[s, kept]^2) < r2) kept <- c(kept, s)
  kept
}
smr2 <- function(bx, sx, by, sy) { zx <- bx / sx; zy <- by / sy; T <- zx^2 * zy^2 / (zx^2 + zy^2); b <- by / bx
list(b = b, se = abs(b) / sqrt(T), p = pchisq(T, 1, lower.tail = FALSE)) }

# Reference allele for alignment: HbA1c-lowering allele for instruments; SLC5A2-expression-lowering allele for rs6565236
ref_allele <- instr_tab[, .(SNP, ref = ifelse(beta_HbA1c_lowering_SD > 0, effect_allele, other_allele), ref_type = "HbA1c-lowering allele")]
LEAD_EQTL <- if (!is.null(REG$eqtl) && nrow(REG$eqtl)) REG$eqtl[which.min(p)] else NULL
if (!is.null(LEAD_EQTL))
  ref_allele <- rbind(ref_allele, data.table(SNP = LEAD_EQTL$rsid, ref = ifelse(LEAD_EQTL$beta > 0, LEAD_EQTL$nea, LEAD_EQTL$ea),
                                             ref_type = "SLC5A2-expression-lowering allele (blood)"))
LOOK_SNPS <- ref_allele$SNP

addon2_txt <- c("ADD-ON 2 RESULTS (auto-generated)", "")

## ---------------------------------------------------------------------------
## 2. PART A - neighbouring-gene eQTL look-up and colocalisation
## ---------------------------------------------------------------------------
message("\n== ADD-ON 2 / A: neighbouring-gene eQTLs (eQTLGen) ==")
genes <- if (!is.null(GENE_LIST_OVERRIDE)) as.data.table(GENE_LIST_OVERRIDE) else {
  g <- ens_get(sprintf("/overlap/region/human/%d:%d-%d?feature=gene", COLOC_CHR, GENE_START - NEIGHBOUR_FLANK, GENE_END + NEIGHBOUR_FLANK))
  if (is.null(g) || !NROW(g)) NULL else as.data.table(g)[biotype == "protein_coding", .(gene_id = id, symbol = fifelse(is.na(external_name) | external_name == "", id, external_name), start, end)]
}
nb_lookup <- NULL; nb_summary <- NULL; nb_coloc <- NULL
if (is.null(genes) || !nrow(genes)) {
  message("  Ensembl REST not reachable - set GENE_LIST_OVERRIDE <- data.frame(gene_id = ..., symbol = ...) and re-run.")
  addon2_txt <- c(addon2_txt, "A. Neighbouring genes: Ensembl not reachable - not run.")
} else {
  message("  ", nrow(genes), " protein-coding genes within +/-", NEIGHBOUR_FLANK / 1000, " kb")
  rows <- list()
  for (i in seq_len(nrow(genes))) {
    a <- safe_assoc(LOOK_SNPS, paste0("eqtl-a-", genes$gene_id[i])); Sys.sleep(0.2)
    if (is.null(a)) next
    a <- merge(a[, .(SNP = rsid, ea = toupper(ea), nea = toupper(nea), beta, se, p)], ref_allele, by = "SNP")
    a[, beta_aligned := fifelse(ea == ref, beta, fifelse(nea == ref, -beta, NA_real_))]
    rows[[length(rows) + 1]] <- cbind(genes[i, .(gene_id, symbol)], a[, .(SNP, ref_type, beta_aligned, se, p)])
  }
  nb_lookup <- rbindlist(rows, fill = TRUE)
  if (nrow(nb_lookup)) {
    lead_id <- if (!is.null(LEAD_EQTL)) LEAD_EQTL$rsid else NA
    nb_summary <- nb_lookup[, .(n_instruments_tested = sum(SNP %in% instr_tab$SNP),
                                min_p_instruments = suppressWarnings(min(p[SNP %in% instr_tab$SNP])),
                                n_instruments_p5e8 = sum(p < 5e-8 & SNP %in% instr_tab$SNP),
                                dir_HbA1c_lowering_allele = { x <- beta_aligned[SNP %in% instr_tab$SNP & p < 0.05]
                                if (!length(x)) "n.s." else sprintf("%d up / %d down", sum(x > 0), sum(x < 0)) },
                                p_lead_eQTL = if (any(SNP == lead_id)) p[SNP == lead_id][1] else NA_real_,
                                beta_lead_eQTL_SLC5A2_lowering_allele = if (any(SNP == lead_id)) beta_aligned[SNP == lead_id][1] else NA_real_),
                            by = .(gene_id, symbol)][order(min_p_instruments)]
    print(nb_summary)
    # colocalisation of eQTL-bearing genes with HbA1c and BP traits (+/-100 kb of SLC5A2)
    cand <- nb_summary[(min_p_instruments < EQTL_LOOKUP_P | (!is.na(p_lead_eQTL) & p_lead_eQTL < EQTL_LOOKUP_P))]
    from <- GENE_START - COLOC_WINDOW_A; to <- GENE_END + COLOC_WINDOW_A
    traits <- intersect(c("hba1c", "sbp_ukb", "dbp_ukb", "htn_ukb", "htn_fg", "eqtl"), names(REG))
    crow <- list()
    for (j in seq_len(nrow(cand))) {
      key <- paste0("eqtl_", cand$symbol[j]); gid <- paste0("eqtl-a-", cand$gene_id[j])
      d <- tryCatch(clean_ss(fetch_region(gid, from, to)), error = function(e) NULL)
      if (is.null(d) || nrow(d) < 50) next
      nn <- suppressWarnings(median(d$n, na.rm = TRUE)); if (!is.finite(nn)) nn <- 31684   # eQTLGen blood N
      N_REG[[key]] <- nn; COLOC_TYPES[[key]] <- "quant"
      for (tr in setdiff(traits, if (cand$symbol[j] == "SLC5A2") "eqtl" else character())) {
        m <- harm_pair(d, REG[[tr]][position >= from & position <= to]); if (nrow(m) < 50) next
        r <- suppressMessages(coloc.abf(coloc_ds(m, ".1", key), coloc_ds(m, ".2", tr)))$summary
        crow[[length(crow) + 1]] <- data.table(gene = cand$symbol[j], trait = tr, nsnps = r[["nsnps"]],
                                               PP.H3 = r[["PP.H3.abf"]], PP.H4 = r[["PP.H4.abf"]])
      }
    }
    nb_coloc <- rbindlist(crow, fill = TRUE)
    if (nrow(nb_coloc)) print(dcast(nb_coloc, gene ~ trait, value.var = "PP.H4"))
    addon2_txt <- c(addon2_txt, "A. Neighbouring-gene eQTLs (eQTLGen): genes with any look-up SNP at P < 1e-5:",
                    paste0("   ", capture.output(print(cand[, .(symbol, min_p_instruments, n_instruments_p5e8, dir_HbA1c_lowering_allele, p_lead_eQTL)]))),
                    if (!is.null(nb_coloc) && nrow(nb_coloc)) c("   Colocalisation PP.H4 (+/-100 kb):", paste0("   ", capture.output(print(dcast(nb_coloc, gene ~ trait, value.var = "PP.H4"))))),
                    "")
  }
}

## ---------------------------------------------------------------------------
## 3. PART B - glycaemic vs red-cell traits
## ---------------------------------------------------------------------------
message("\n== ADD-ON 2 / B: glycaemic vs red-cell traits ==")
rbc_res <- list(); rbc_dat <- list()
for (k in names(RBC_TRAITS)) {
  cfg <- fill_cfg(k, c(RBC_TRAITS[[k]], list(source = "UK Biobank (Neale lab)", type = "continuous", scale = "SD",
                                             n = NA, role = "Mechanism check", ukb_overlap = "Complete (UK Biobank)")))
  r <- tryCatch(run_mr_block(cfg, full = FALSE), error = function(e) NULL)
  if (is.null(r)) next
  rbc_dat[[k]] <- r
  m <- r$mr[method %in% c("Inverse variance weighted", "Weighted median", "MR Egger"),
            .(method = c(`Inverse variance weighted` = "IVW", `Weighted median` = "Weighted median", `MR Egger` = "MR-Egger")[method], nsnp, b, se, pval)]
  ld <- tryCatch(run_ld_aware(r$dat), error = function(e) NULL)
  if (!is.null(ld)) m <- rbind(m, ld[method == "IVW (LD-corrected)", .(method, nsnp, b, se, pval)])
  rbc_res[[k]] <- cbind(data.table(trait_key = k, trait = cfg$trait), m, data.table(Q_pval = r$het[method == "Inverse variance weighted", Q_pval][1]))
}
rbc_res <- rbindlist(rbc_res, fill = TRUE)
if (nrow(rbc_res)) {
  rbc_res[, `:=`(lo = b - 1.96 * se, hi = b + 1.96 * se)]
  print(rbc_res[, .(trait, method, nsnp, b = signif(b, 3), lo = signif(lo, 3), hi = signif(hi, 3), pval = signif(pval, 3))])
  addon2_txt <- c(addon2_txt, "B. Effect of genetically lower HbA1c (per 1-SD, SLC5A2 instruments) on glucose and red-cell traits (SD units):",
                  paste0("   ", capture.output(print(rbc_res[method %in% c("IVW", "IVW (LD-corrected)"),
                                                             .(trait, method, nsnp, b = round(b, 3), lo = round(lo, 3), hi = round(hi, 3), pval = signif(pval, 3))]))), "")
} else message("  no red-cell traits available")

# Per-variant z-score matrix aligned to the HbA1c-lowering allele
z_from_res <- function(r, label) {
  d <- as.data.table(r$dat); s <- sign(d$beta.exposure)
  d[, .(SNP, trait = label, z = (beta.outcome / se.outcome) * s)]
}
zl <- list(instr_tab[, .(SNP, trait = "HbA1c (lower)", z = beta_HbA1c_lowering_SD / se * sign(beta_HbA1c_lowering_SD))])
for (k in names(rbc_dat)) zl[[length(zl) + 1]] <- z_from_res(rbc_dat[[k]], rbc_dat[[k]]$cfg$trait)
main_lab <- c(t2d_fg = "Type 2 diabetes (FinnGen)", htn_ukb = "Hypertension (UKB)", htn_fg = "Hypertension (FinnGen)",
              sbp_ukb = "Systolic BP", dbp_ukb = "Diastolic BP")
for (k in intersect(names(main_lab), names(RES))) zl[[length(zl) + 1]] <- z_from_res(RES[[k]], main_lab[[k]])
if (exists("dir_tab") && !is.null(dir_tab))
  zl[[length(zl) + 1]] <- dir_tab[, .(SNP, trait = "SLC5A2 expression, blood (eQTLGen)",
                                      z = beta_SLC5A2_expression / se_eqtl * sign(beta_HbA1c_lowering_SD))]
if (exists("gtex_tab") && !is.null(gtex_tab) && "t_HbA1c_lowering_allele" %in% names(gtex_tab))
  zl[[length(zl) + 1]] <- gtex_tab[tissue == "Kidney_Cortex" & SNP %in% instr_tab$SNP & !is.na(t_HbA1c_lowering_allele),
                                   .(SNP, trait = "SLC5A2 expression, kidney cortex (GTEx)", z = t_HbA1c_lowering_allele)]
zmat <- rbindlist(zl, fill = TRUE)
# All rows are already per HbA1c-LOWERING allele: outcome z is multiplied by sign(beta.exposure), where
# beta.exposure is the HbA1c-lowering effect of the effect allele (exposure was multiplied by -1).
# No further flip is needed (a second flip would reverse rs3116150, the one variant with a negative beta).

## ---------------------------------------------------------------------------
## 4. PART C - SGLT2 partner genes (supplementary)
## ---------------------------------------------------------------------------
message("\n== ADD-ON 2 / C: partner genes PDZK1IP1 (MAP17) and SLC9A3 (NHE3) ==")
partner_res <- list(); partner_instr <- list()
fetch_region_chr <- function(id, chr, from, to, chunk = 200000) {
  starts <- seq(from, to, by = chunk)
  rbindlist(lapply(starts, function(s) {
    r <- tryCatch(ieugwasr::associations(variants = sprintf("%s:%d-%d", chr, s, min(s + chunk - 1, to)), id = id, proxies = 0),
                  error = function(e) NULL)
    if (is.null(r) || !NROW(r)) NULL else as.data.table(r)
  }), fill = TRUE)
}
hb_cfg2 <- fill_cfg("hba1c_out", list(id = EXPOSURE_ID, trait = "HbA1c", source = "UK Biobank (Neale lab)", type = "continuous",
                                      scale = "SD", n = EXPOSURE_N, role = "Instrument check", ukb_overlap = "None (eQTLGen)"))
partner_out <- c(cfgs[intersect(c("sbp_ukb", "dbp_ukb", "htn_ukb", "htn_fg", "t2d_fg"), names(cfgs))], list(hba1c_out = hb_cfg2))
for (sym in names(PARTNERS)) {
  info <- if (!is.null(PARTNER_OVERRIDE[[sym]])) PARTNER_OVERRIDE[[sym]] else {
    x <- ens_get(paste0("/lookup/symbol/homo_sapiens/", sym))
    if (is.null(x)) NULL else list(id = x$id, chr = x$seq_region_name, start = x$start, end = x$end)
  }
  if (is.null(info)) { message("  ", sym, ": Ensembl not reachable (set PARTNER_OVERRIDE)"); next }
  d <- clean_ss(fetch_region_chr(paste0("eqtl-a-", info$id), info$chr, max(1, info$start - 500000), info$end + 500000))
  if (is.null(d) || !nrow(d)) { message("  ", sym, ": no eQTLGen data"); next }
  cand <- head(d[p < PARTNER_P][order(p)], 500)   # LD API limit
  if (!nrow(cand)) { message("  ", sym, ": no cis-eQTL at P<5e-8"); partner_instr[[sym]] <- data.table(gene = sym, note = "no cis-eQTL at P<5e-8"); next }
  R <- if (nrow(cand) > 1) ld_aligned2(cand$rsid, cand$ea, cand$nea) else NULL
  inst <- if (is.null(R)) cand$rsid[1] else greedy_clump2(cand$rsid, cand$p, R, PARTNER_CLUMP_R2)
  message(sprintf("  %s: %d cis-eQTL variants at P<5e-8; %d independent instrument(s)", sym, nrow(cand), length(inst)))
  partner_instr[[sym]] <- cand[rsid %in% inst, .(gene = sym, SNP = rsid, ea, nea, eaf, beta, se, p)]
  ex <- format_data(as.data.frame(cand[rsid %in% inst]), type = "exposure", snp_col = "rsid", beta_col = "beta", se_col = "se",
                    eaf_col = "eaf", effect_allele_col = "ea", other_allele_col = "nea", pval_col = "p", samplesize_col = "n")
  ex$beta.exposure <- -ex$beta.exposure; ex$id.exposure <- paste0(sym, "_lower"); ex$exposure <- paste("Lower", sym, "expression")
  for (k in names(partner_out)) {
    cfg <- partner_out[[k]]; out <- get_outcome(cfg, inst); if (is.null(out)) next
    h <- harmonise_data(ex, out, action = 2); h <- h[h$mr_keep, ]; if (!nrow(h)) next
    est <- if (nrow(h) == 1) { s <- smr2(h$beta.exposure, h$se.exposure, h$beta.outcome, h$se.outcome)
    data.table(method = "Wald ratio (SMR test)", nsnp = 1, b = s$b, se = s$se, pval = s$p)
    } else { m <- as.data.table(mr(h, method_list = "mr_ivw")); data.table(method = "IVW", nsnp = m$nsnp, b = m$b, se = m$se, pval = m$pval) }
    partner_res[[length(partner_res) + 1]] <- cbind(data.table(gene = sym, protein = PARTNERS[[sym]], outcome = cfg$trait, source = cfg$source,
                                                               beta_scale = ifelse(cfg$type == "binary", "log-odds", "SD")), est)
  }
}
partner_res <- rbindlist(partner_res, fill = TRUE); partner_instr <- rbindlist(partner_instr, fill = TRUE)
if (nrow(partner_res)) {
  partner_res[, `:=`(est = ifelse(beta_scale == "log-odds", exp(b), b), lo = ifelse(beta_scale == "log-odds", exp(b - 1.96 * se), b - 1.96 * se),
                     hi = ifelse(beta_scale == "log-odds", exp(b + 1.96 * se), b + 1.96 * se))]
  print(partner_res[, .(gene, outcome, source, method, nsnp, est = signif(est, 3), lo = signif(lo, 3), hi = signif(hi, 3), pval = signif(pval, 3))])
  addon2_txt <- c(addon2_txt, "C. Partner genes - per 1-SD LOWER expression (eQTLGen whole blood):",
                  paste0("   ", capture.output(print(partner_res[, .(gene, outcome, source, method, nsnp, est = round(est, 3),
                                                                     lo = round(lo, 3), hi = round(hi, 3), pval = signif(pval, 3))]))), "")
}

## ---------------------------------------------------------------------------
## 5. PART D - STRING protein-protein interaction network (supplementary)
## ---------------------------------------------------------------------------
message("\n== ADD-ON 2 / D: STRING network for SGLT2 (SLC5A2) ==")
string_get <- function(path, query) {
  r <- tryCatch(httr::GET(paste0("https://string-db.org/api/", path), query = query, httr::timeout(60)), error = function(e) NULL)
  if (is.null(r) || httr::status_code(r) != 200) NULL else r
}
string_partners <- NULL; string_edges <- NULL
rp <- string_get("tsv/interaction_partners", list(identifiers = "SLC5A2", species = 9606, limit = STRING_LIMIT,
                                                  required_score = STRING_MIN_SCORE, caller_identity = "SGLT2_MR_study"))
if (!is.null(rp)) {
  string_partners <- fread(text = httr::content(rp, as = "text", encoding = "UTF-8"))
  string_partners <- string_partners[order(-score)]
  print(string_partners[, .(partner = preferredName_B, combined_score = score, experimental = escore, database = dscore, textmining = tscore)])
  ids <- unique(c("SLC5A2", string_partners$preferredName_B))
  rn <- string_get("tsv/network", list(identifiers = paste(ids, collapse = "\r"), species = 9606,
                                       required_score = STRING_MIN_SCORE, caller_identity = "SGLT2_MR_study"))
  if (!is.null(rn)) string_edges <- unique(fread(text = httr::content(rn, as = "text", encoding = "UTF-8"))[, .(a = preferredName_A, b = preferredName_B, score)])
  ri <- string_get("highres_image/network", list(identifiers = paste(ids, collapse = "\r"), species = 9606, network_flavor = "evidence",
                                                 required_score = STRING_MIN_SCORE, caller_identity = "SGLT2_MR_study"))
  if (!is.null(ri)) { writeBin(httr::content(ri, as = "raw"), file.path(OUT, "figures", "FigureS9_STRING_SLC5A2_network_STRINGimage.png"))
    message("  saved STRING image: FigureS9_STRING_SLC5A2_network_STRINGimage.png") }
  addon2_txt <- c(addon2_txt, "D. STRING (v12) interaction partners of SGLT2 (combined score >= 0.4):",
                  paste0("   ", capture.output(print(string_partners[, .(partner = preferredName_B, combined = score, experimental = escore, database = dscore)]))), "")
} else {
  message("  STRING API not reachable - open https://string-db.org, search SLC5A2 (Homo sapiens), export the network image and partner table.")
  addon2_txt <- c(addon2_txt, "D. STRING API not reachable - see console note for manual export.", "")
}

## ---------------------------------------------------------------------------
## 6. Figures
## ---------------------------------------------------------------------------
message("\n== ADD-ON 2 figures ==")
# S6: neighbouring genes - strength of association with the instruments and the blood eQTL lead
if (!is.null(nb_summary) && nrow(nb_summary)) {
  ns <- melt(nb_summary[, .(symbol, `HbA1c instruments (min P)` = -log10(pmax(min_p_instruments, 1e-300)),
                            `Blood SLC5A2 eQTL lead (rs6565236)` = -log10(pmax(p_lead_eQTL, 1e-300)))],
             id.vars = "symbol", variable.name = "variants", value.name = "mlog10p")
  ns <- ns[is.finite(mlog10p)]
  ns[, symbol := factor(symbol, levels = nb_summary[order(min_p_instruments, decreasing = TRUE), symbol])]
  figS6 <- ggplot(ns, aes(mlog10p, symbol, colour = variants, shape = variants)) +
    geom_vline(xintercept = -log10(5e-8), linetype = 3, colour = "grey30", linewidth = 0.3) +
    geom_point(size = 2.2, position = position_dodge(width = 0.5)) +
    scale_colour_manual(values = c(PAL[["blue"]], PAL[["orange"]]), name = NULL) + scale_shape_manual(values = c(16, 17), name = NULL) +
    labs(x = expression(-log[10](italic(P))~"for gene expression (eQTLGen, whole blood)"), y = NULL,
         caption = sprintf("Protein-coding genes within +/-%d kb of SLC5A2. Dotted line: P = 5e-8.", NEIGHBOUR_FLANK / 1000)) + theme_pub(8)
  save_fig(figS6, "FigureS6_neighbouring_gene_eQTLs", 150, 30 + 5 * uniqueN(ns$symbol))
}
# S7: per-variant z-score heatmap (aligned to HbA1c-lowering allele)
if (nrow(zmat)) {
  zmat[, SNP := factor(SNP, levels = instr_tab[order(pos), SNP])]
  trait_order <- c("HbA1c (lower)", "Glucose (random)", "Type 2 diabetes (FinnGen)", "Haemoglobin concentration", "Red blood cell count",
                   "Haematocrit", "Mean corpuscular volume", "Mean corpuscular haemoglobin", "Red cell distribution width", "Reticulocyte count",
                   "SLC5A2 expression, kidney cortex (GTEx)", "SLC5A2 expression, blood (eQTLGen)", "Systolic BP", "Diastolic BP",
                   "Hypertension (UKB)", "Hypertension (FinnGen)")
  zmat <- zmat[trait %in% trait_order & !is.na(SNP)]
  zmat[, trait := factor(trait, levels = trait_order[trait_order %in% trait])]
  zmat[, zc := pmax(pmin(z, 8), -8)]
  zmat[, lab := ifelse(abs(z) >= qnorm(0.975), ifelse(abs(z) >= 5.45, "**", "*"), "")]
  figS7 <- ggplot(zmat, aes(trait, SNP, fill = zc)) +
    geom_tile(colour = "white", linewidth = 0.6) + geom_text(aes(label = lab), size = 3, colour = "grey15", vjust = 0.75) +
    scale_fill_gradient2(low = PAL[["blue"]], mid = "#f2f2f2", high = PAL[["orange"]], midpoint = 0, limits = c(-8, 8),
                         name = "z (HbA1c-lowering\nallele; capped at |8|)") +
    labs(x = NULL, y = NULL, caption = "* P < 0.05; ** P < 5e-8. Orange = positive association with the HbA1c-lowering allele.") +
    theme_pub(8) + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right", panel.grid = element_blank())
  save_fig(figS7, "FigureS7_variant_trait_heatmap", 183, 130)
}
# S8: partner-gene MR forest
if (nrow(partner_res)) {
  pr <- copy(partner_res); pr[, row := paste0(outcome, " - ", source)]
  mk <- function(d, bin) {
    g <- ggplot(d, aes(est, row, colour = gene, shape = gene)) +
      geom_vline(xintercept = if (bin) 1 else 0, linetype = 2, colour = "grey40", linewidth = 0.3) +
      geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, orientation = "y", linewidth = 0.45, position = position_dodge(width = 0.5)) +
      geom_point(size = 2, position = position_dodge(width = 0.5)) +
      scale_colour_manual(values = c(PDZK1IP1 = PAL[["violet"]], SLC9A3 = PAL[["aqua"]]), name = NULL) +
      scale_shape_manual(values = c(PDZK1IP1 = 16, SLC9A3 = 17), name = NULL) +
      labs(x = if (bin) "OR per 1-SD lower expression" else "SD per 1-SD lower expression", y = NULL) + theme_pub(8)
    if (bin) g + scale_x_log10() else g
  }
  pb <- pr[beta_scale == "log-odds"]; pc <- pr[beta_scale != "log-odds"]
  figS8 <- if (nrow(pb) && nrow(pc)) mk(pb, TRUE) + mk(pc, FALSE) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "A") &
    theme(legend.position = "bottom") else mk(pr, all(pr$beta_scale == "log-odds"))
  save_fig(figS8, "FigureS8_partner_gene_MR", 183, 80)
}
# S10: publication-style STRING network (SLC5A2 centre; partners on a circle; edge width = combined score)
if (!is.null(string_partners) && nrow(string_partners)) {
  nodes <- data.table(name = c("SLC5A2", string_partners$preferredName_B))
  k <- nrow(nodes) - 1; ang <- seq(0, 2 * pi, length.out = k + 1)[-(k + 1)]
  nodes[, `:=`(x = c(0, cos(ang)), y = c(0, sin(ang)))]
  nodes[, group := fifelse(name == "SLC5A2", "SGLT2", fifelse(name %in% names(PARTNERS), "Tested partner (MAP17 / NHE3)", "Other partner"))]
  ed <- if (!is.null(string_edges) && nrow(string_edges)) string_edges else string_partners[, .(a = "SLC5A2", b = preferredName_B, score)]
  ed <- merge(merge(ed, nodes[, .(a = name, x1 = x, y1 = y)], by = "a"), nodes[, .(b = name, x2 = x, y2 = y)], by = "b")
  gcols <- c(SGLT2 = PAL[["red"]], `Tested partner (MAP17 / NHE3)` = PAL[["orange"]], `Other partner` = PAL[["blue"]])
  figS10 <- ggplot() +
    geom_segment(data = ed, aes(x1, y1, xend = x2, yend = y2, linewidth = score), colour = "grey70", alpha = 0.8) +
    geom_point(data = nodes, aes(x, y, fill = group), shape = 21, size = 7, colour = "white", stroke = 1) +
    geom_text(data = nodes, aes(ifelse(name == "SLC5A2", 0, x * 1.22), ifelse(name == "SLC5A2", -0.14, y * 1.22), label = name),
              size = 3, fontface = ifelse(nodes$name == "SLC5A2", "bold", "plain")) +
    expand_limits(x = c(-1.45, 1.45), y = c(-1.35, 1.35)) +
    scale_fill_manual(values = gcols, name = NULL) + scale_linewidth(range = c(0.3, 1.8), name = "STRING combined score") +
    coord_equal() + theme_void(base_size = 9) + theme(legend.position = "bottom", legend.box = "vertical",
                                                      plot.caption = element_text(size = 7)) +
    labs(caption = sprintf("STRING v12, Homo sapiens, combined score >= %.1f, top %d partners of SLC5A2.", STRING_MIN_SCORE / 1000, STRING_LIMIT))
  save_fig(figS10, "FigureS10_STRING_SLC5A2_network", 150, 150)
}

## ---------------------------------------------------------------------------
## 7. Tables S23-S28 appended to the workbook
## ---------------------------------------------------------------------------
message("\n== ADD-ON 2 tables ==")
ADD2 <- list(
  S23 = list(t = "Neighbouring-gene eQTL look-up (eQTLGen): HbA1c instruments and blood SLC5A2 eQTL lead, aligned to the reference allele", d = nb_lookup),
  S24 = list(t = "Neighbouring-gene summary and colocalisation (PP.H3/PP.H4) with HbA1c, BP and hypertension (+/-100 kb of SLC5A2)",
             d = if (!is.null(nb_summary)) { if (!is.null(nb_coloc) && nrow(nb_coloc)) merge(nb_summary, dcast(nb_coloc, gene ~ trait, value.var = "PP.H4"),
                                                                                             by.x = "symbol", by.y = "gene", all.x = TRUE) else nb_summary } else NULL),
  S25 = list(t = "Effect of genetically lower HbA1c (SLC5A2 instruments) on glucose and red-cell traits", d = rbc_res),
  S26 = list(t = "Per-variant z-scores across traits, aligned to the HbA1c-lowering allele", d = if (nrow(zmat)) dcast(zmat, SNP ~ trait, value.var = "z") else NULL),
  S27 = list(t = "Partner-gene expression-anchored MR: PDZK1IP1 (MAP17) and SLC9A3 (NHE3), per 1-SD lower expression",
             d = if (nrow(partner_res)) partner_res else if (nrow(partner_instr)) partner_instr else NULL),
  S28 = list(t = "STRING v12 interaction partners of SGLT2 (SLC5A2)", d = string_partners))
ADD2 <- Filter(function(x) !is.null(x$d) && nrow(x$d) > 0, ADD2)
xlsx <- file.path(OUT, "tables", "Supplementary_Tables_SGLT2_MR.xlsx")
wb <- if (file.exists(xlsx)) openxlsx::loadWorkbook(xlsx) else openxlsx::createWorkbook()
hs <- openxlsx::createStyle(textDecoration = "bold", fgFill = "#E8EEF7", border = "bottom")
ts <- openxlsx::createStyle(textDecoration = "bold", fontSize = 12)
for (nm in names(ADD2)) {
  sh <- paste0("Table_", nm); if (sh %in% names(wb)) openxlsx::removeWorksheet(wb, sh)
  openxlsx::addWorksheet(wb, sh)
  openxlsx::writeData(wb, sh, paste0("Supplementary Table ", nm, ". ", ADD2[[nm]]$t), startRow = 1); openxlsx::addStyle(wb, sh, ts, rows = 1, cols = 1)
  openxlsx::writeData(wb, sh, ADD2[[nm]]$d, startRow = 3, headerStyle = hs)
  openxlsx::freezePane(wb, sh, firstActiveRow = 4); openxlsx::setColWidths(wb, sh, cols = seq_len(ncol(ADD2[[nm]]$d)), widths = "auto")
  fwrite(ADD2[[nm]]$d, file.path(OUT, "tables", paste0("Supplementary_Table_", nm, ".csv")))
}
openxlsx::saveWorkbook(wb, xlsx, overwrite = TRUE)
message("  appended ", paste(names(ADD2), collapse = ", "), " to ", basename(xlsx))

writeLines(addon2_txt, file.path(OUT, "Manuscript_numbers_addon2.txt")); cat(addon2_txt, sep = "\n")
message("\nADD-ON 2 DONE. Figures S6-S10, Tables S23-S28, Manuscript_numbers_addon2.txt")





data.table::uniqueN(data.table::fread("SGLT2_MR_reanalysis/tables/Supplementary_Table_S23.csv")$gene_id)

library(data.table)
z <- fread("SGLT2_MR_reanalysis/tables/Supplementary_Table_S26.csv")
tr <- intersect(c("Glucose (random)", "Red cell distribution width", "Reticulocyte count",
                  "Red blood cell count", "Systolic BP"), names(z))

# 1. For each trait: how many variants are nominally significant, and in which direction
print(rbindlist(lapply(tr, function(t) { x <- z[[t]]
data.table(trait = t, n = sum(!is.na(x)), p05 = sum(abs(x) >= 1.96, na.rm = TRUE),
           up = sum(x >= 1.96, na.rm = TRUE), down = sum(x <= -1.96, na.rm = TRUE)) })))

# 2. Where rs6565234 sits
print(z[SNP == "rs6565234", c("SNP", tr), with = FALSE])

# 3. Which variants are glycaemic, red-cell, or both
z[, glucose  := abs(`Glucose (random)`) >= 1.96]
z[, red_cell := abs(`Red cell distribution width`) >= 1.96 | abs(`Reticulocyte count`) >= 1.96]
print(z[, .(SNP, glucose, red_cell)])

