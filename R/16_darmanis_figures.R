# ============================================================
# 16_darmanis_figures.R  --  QC and result figures
#
# Ordered so that the plots that could invalidate everything come FIRST.
# Panels 1-4 are about whether the malignant call is trustworthy; panels 5-7
# are about whether the regional comparison is confounded; only panels 8-11
# show the actual hypotheses. If 1-7 look bad, 8-11 are not results.
#
# Writes one multi-page PDF plus individual PNGs.
# ============================================================

R_DIR_BOOT <- Sys.getenv("GOGROW_R", unset = "R")
source(file.path(R_DIR_BOOT, "00_config_sc.R"))
source(file.path(R_DIR_BOOT, "utils_sc.R"))
suppressWarnings(suppressMessages({ library(Seurat); library(ggplot2) }))

theme_set(theme_bw(base_size = 11))
srt <- readRDS(file.path(CACHE, "darmanis_scored.rds"))
md  <- srt@meta.data
md$region <- factor(md$region, levels = c("core", "periphery", "distant"))
cnvcol <- intersect(c("cnv_gbm", "cnv_score"), names(md))[1]

PDF <- file.path(FIG_DIR, "darmanis_qc_report.pdf")
pdf(PDF, width = 9, height = 6, onefile = TRUE)
plots <- list()
add <- function(name, p) {
  plots[[name]] <<- p
  r <- try(print(p), silent = TRUE)
  if (inherits(r, "try-error")) message("panel failed: ", name)
  try(ggsave(file.path(FIG_DIR, paste0(name, ".png")), p,
             width = 9, height = 6, dpi = 150), silent = TRUE)
}

## ---- 1. CNV score: does the malignant call separate anything? ----
if (!is.na(cnvcol)) {
  cut <- suppressWarnings(max(md[[cnvcol]][!md$malignant], na.rm = TRUE))
  add("01_cnv_hist_by_patient",
      ggplot(md, aes(x = .data[[cnvcol]], fill = region)) +
        geom_histogram(bins = 60, position = "identity", alpha = .55) +
        geom_vline(xintercept = cut, linetype = 2) +
        facet_wrap(~patient, scales = "free_y") +
        labs(title = "1. CNV score by patient (dashed = malignant threshold)",
             subtitle = "Want: clear bimodality, and the periphery mode overlapping the core mode.\nA unimodal smear means the threshold is arbitrary and every downstream number inherits that.",
             x = cnvcol))

  add("02_cnv_by_region",
      ggplot(md, aes(x = region, y = .data[[cnvcol]], fill = region)) +
        geom_violin(alpha = .5, scale = "width") +
        geom_boxplot(width = .15, outlier.size = .4) +
        geom_hline(yintercept = cut, linetype = 2) +
        facet_wrap(~patient) +
        labs(title = "2. CNV score by region -- 'distant' is the negative control",
             subtitle = "Distant tissue should sit BELOW the threshold. Cells above it there are false positives,\nand the same false-positive rate applies to the periphery set H1 depends on."))
}

## ---- 3. how many malignant cells actually exist ----
cnt <- as.data.frame(table(patient = md$patient, region = md$region,
                           malignant = md$malignant))
add("03_malignant_counts",
    ggplot(subset(cnt, malignant == "TRUE"),
           aes(x = region, y = Freq, fill = region)) +
      geom_col() + geom_text(aes(label = Freq), vjust = -0.3, size = 3) +
      facet_wrap(~patient) +
      labs(title = "3. Malignant cells per patient per region",
           subtitle = "Below ~20 in a cell, that patient contributes nothing to H1.\nThis plot decides whether this arm is a test or a description.",
           y = "malignant cells"))

## ---- 4. selection: were the two regions sampled the same way? ----
if ("selection" %in% names(md)) {
  add("04_selection_composition",
      ggplot(md, aes(x = region, fill = selection)) +
        geom_bar(position = "fill") +
        facet_wrap(~patient) +
        labs(title = "4. Panning strategy composition by region",
             subtitle = "Selection is an experimental intervention, not a covariate. If the mixes differ,\nH1 compares two different experiments and no adjustment repairs it.",
             y = "proportion of cells"))
}

## ---- 5-6. the depth confound ----
mal <- subset(md, malignant & region %in% c("core", "periphery"))
add("05_depth_by_region",
    ggplot(mal, aes(x = region, y = nFeature_RNA, fill = region)) +
      geom_violin(alpha = .5, scale = "width") +
      geom_boxplot(width = .15, outlier.size = .4) +
      facet_wrap(~patient) +
      labs(title = "5. Sequencing depth, malignant cells only",
           subtitle = "Periphery ran ~20% shallower. A cycling call is a threshold on a score built from\ndetected genes, so a depth gap manufactures a regional effect on its own."))

add("06_depth_vs_cycling",
    ggplot(mal, aes(x = log10(nFeature_RNA), y = cc_max, colour = region)) +
      geom_point(size = .6, alpha = .4) +
      geom_smooth(method = "loess", se = TRUE, linewidth = .7) +
      geom_hline(yintercept = CYCLING_CUT, linetype = 2) +
      labs(title = "6. Cycling score vs depth",
           subtitle = "If the curves overlap, region adds nothing beyond depth. Vertical separation between\nthe two lines at matched depth is the part of H1 that depth cannot explain."))

if ("ercc_ratio" %in% names(md))
  add("07_ercc_by_region",
      ggplot(mal, aes(x = region, y = log10(pmax(ercc_ratio, 1e-6)), fill = region)) +
        geom_violin(alpha = .5, scale = "width") + geom_boxplot(width = .15) +
        facet_wrap(~patient) +
        labs(title = "7. Spike-in RNA content (log10 ERCC : non-ERCC)",
             subtitle = "Not derived from the expression vector, so unlike a purity proxy it cannot absorb\nthe biology. Higher ratio = less endogenous RNA.",
             y = "log10 ERCC ratio"))

## ---- 8. the cycling threshold itself ----
add("08_ccmax_distribution",
    ggplot(mal, aes(x = cc_max, fill = region)) +
      geom_density(alpha = .45) +
      geom_vline(xintercept = CYCLING_CUT_SWEEP, linetype = c(2, 3, 4)) +
      labs(title = "8. Cycling score distribution, malignant cells",
           subtitle = "Lines = the three thresholds swept in step 14. If the distribution is smooth and\nunimodal, 'cycling' is a cut through a continuum, not a discovered population."))

## ---- 9. H1 ----
h1 <- try(read.delim(file.path(TAB_DIR, "h1_per_patient_cnv_primary.tsv")), silent = TRUE)
if (!inherits(h1, "try-error"))
  add("09_h1_cycling_fraction",
      ggplot(h1, aes(x = region, y = p_cycling, colour = region)) +
        geom_point(size = 3) +
        geom_errorbar(aes(ymin = lo, ymax = hi), width = .15) +
        geom_text(aes(label = paste0("n=", n_cells)), vjust = -1.2, size = 3,
                  show.legend = FALSE) +
        facet_wrap(~patient) +
        labs(title = "9. H1: P(cycling | malignant cell) by region",
             subtitle = "Wilson intervals. Read the CONSISTENCY of the direction across patients,\nnot the width of any single interval.",
             y = "cycling fraction"))

## ---- 10. H2 compositional null ----
h2 <- try(readRDS(file.path(CACHE, "h2_compositional_null.rds")), silent = TRUE)
if (!inherits(h2, "try-error"))
  add("10_h2_compositional_null",
      ggplot(data.frame(rho = h2$null_draws), aes(x = rho)) +
        geom_histogram(bins = 50, fill = "grey70") +
        geom_vline(xintercept = h2$observed, colour = "red", linewidth = 1) +
        geom_vline(xintercept = c(h2$null_q025, h2$null_q975), linetype = 2) +
        labs(title = "10. H2: observed invasion-proliferation correlation vs compositional null",
             subtitle = paste0("red = observed (", round(h2$observed, 3),
                               "); grey = expression-matched random gene sets; dashed = null 95%.\n",
                               "Inside the band means the correlation is an artefact of scoring two modules off one library."),
             x = "Spearman rho"))

## ---- 11. H2 raw, and the purity-proxy worry ----
malc <- subset(md, malignant)
add("11_invasion_vs_prolif",
    ggplot(malc, aes(x = INVASION, y = PROLIF, colour = region)) +
      geom_point(size = .6, alpha = .4) +
      geom_smooth(method = "lm", se = TRUE, linewidth = .7) +
      facet_wrap(~patient) +
      labs(title = "11. Invasion vs proliferation score, malignant cells",
           subtitle = "Per patient, because a pooled correlation across 4 patients can be produced\nentirely by between-patient differences."))

add("12_invasion_vs_normal_signal",
    ggplot(malc, aes(x = INVASION, y = NEURONAL, colour = region)) +
      geom_point(size = .6, alpha = .4) +
      geom_smooth(method = "lm", se = FALSE, linewidth = .7) +
      labs(title = "12. Is INVASION reading normal brain?",
           subtitle = "If invasion tracks the neuronal signature, the H2 correlation is dilution\nin different clothing -- the same trap Ivy GAP fell into."))

dev.off()
msg("wrote ", PDF)
msg("individual PNGs in ", FIG_DIR)
