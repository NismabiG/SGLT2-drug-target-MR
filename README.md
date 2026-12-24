# Genetic and pharmacological discordance at the SLC5A2 locus: drug-target Mendelian randomization

Analysis code for:

> Nisamudheen NA, Jaguri A, Al-Khawaja F, Velayutham D, Jithesh PV. *Dissecting genetic and pharmacological discordance at the SLC5A2 locus: implications for drug-target validation.* (manuscript submitted)

The code reproduces all Mendelian randomization (MR), colocalization, expression-anchored MR, kidney eQTL, neighboring-gene, red blood cell trait and partner-gene analyses, together with Figures 2–6 and the Additional file figures and Tables S1–S28.

## Scripts

Run in order from the repository root.

| Script | What it does | Runtime |
|---|---|---|
| `R/01_main_analysis.R` | Full analysis: instrument construction (14 *SLC5A2* cis-variants, oriented to HbA1c lowering), two-sample MR, LD-corrected and clumped analyses, independent outcome assessment in FinnGen, type 2 diabetes as pharmacological benchmark, colocalization (coloc.abf, coloc.susie), expression-anchored MR, GTEx kidney look-up, neighboring genes, glycemic and red-cell traits, partner genes and STRING. Writes figures, supplementary tables and a file of manuscript numbers. | 15–40 min (API calls) |
| `R/02_primary_LDcorrected_and_meta.R` | Reports the primary analysis (IVW for correlated instruments, LD-corrected) and the fixed-effect meta-analysis of UK Biobank and FinnGen hypertension. Reads the saved results; no API calls. | seconds |
| `R/03_Figure2_LDprimary.R` | Earlier version of Figure 2 (LD-corrected estimate as primary). Superseded by `04_main_figures.R`; kept for reference. | seconds |
| `R/04_main_figures.R` | Draws the main Figures 2–6 and Figure S5 of the submitted manuscript (regional and colocalization plots, HbA1c- vs expression-anchored comparison, glycemic and erythrocytic profiles, tissue and neighboring-gene expression). Reads the saved results; no API calls. | under a minute |

Outputs are written to `SGLT2_MR_reanalysis/` (`figures/`, `figures_GenomeMedicine/`, `tables/`, `intermediate/`).

## Primary analysis

The primary analysis is inverse-variance weighted MR for correlated instruments (`MendelianRandomization`, `correl = TRUE`) using a 1000 Genomes EUR LD matrix (13 variants; rs6565234 is absent from the reference panel). Clumped instruments (r² < 0.1, < 0.01, < 0.001), conventional IVW, weighted median, weighted and simple mode, and MR-Egger are sensitivity analyses. All estimates are per 1-SD genetically lower HbA1c on the inverse-rank-normalized scale; this SD is not equated with a fixed change in mmol/mol.

## Requirements

- R ≥ 4.2 (analyses were run in R 4.5.1; see `sessionInfo.txt` for package versions)
- Packages: TwoSampleMR, MendelianRandomization, ieugwasr, coloc, susieR, data.table, ggplot2, patchwork, ggrepel, openxlsx, officer, flextable, psych, httr, jsonlite. Missing packages are installed by `01_main_analysis.R`.
- An OpenGWAS token. Request one at <https://api.opengwas.io> and store it in `~/.Renviron`:

  ```
  OPENGWAS_JWT=your_token_here
  ```

  Then restart R. Never write the token into a script.
- Optional: a local 1000 Genomes EUR PLINK reference (<http://fileserve.mrcieu.ac.uk/ld/1kg.v3.tgz>). Set `LD_BFILE` in `01_main_analysis.R`; leave it as `NA` to use the OpenGWAS LD service.

## Data sources

All data are publicly available summary statistics:

- HbA1c and blood pressure: UK Biobank via IEU OpenGWAS (`ukb-d-30750_irnt`, `ukb-b-20175`, `ukb-b-7992`)
- Hypertension: Dönertaş et al. 2021 (`ebi-a-GCST90038604`) and FinnGen R5 (`finn-b-I9_HYPTENS`)
- Type 2 diabetes: FinnGen R5 (`finn-b-E4_DM2`)
- Blood eQTLs: eQTLGen; kidney cortex eQTLs: GTEx v8
- Protein interactions: STRING v12

Dataset identifiers, sample sizes and unit conversions are listed in Table S2.

## License

MIT (see `LICENSE`).
