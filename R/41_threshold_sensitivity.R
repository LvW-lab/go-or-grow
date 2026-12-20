# ============================================================
# 41_threshold_sensitivity.R
#
# The malignant threshold is a free parameter, and we already moved it once
# (1% -> 5% FPR) because the first setting left too few periphery cells. That
# is exactly the analytic flexibility that produces results which do not
# replicate. The fix is not to defend one value but to report the whole curve:
# if the regional effect is stable across the ladder, the choice did not make
# the finding; if it flips, the finding IS the choice.
#
# It also quantifies the asymmetry that matters here. A fixed FPR produces
# false positives in proportion to the number of NON-malignant cells present.
# The periphery CD45- compartment is mostly normal brain, so prevalence is low
# and positive predictive value is worse there than in the core. False
# positives are normal cells, which do not cycle -- so they drag the periphery
# cycling fraction down and manufacture support for go-or-grow. Relaxing the
# cut makes this worse, not better.
# ============================================================
R_DIR_BOOT <- Sys.getenv("GOGROW_R", unset = "R")
source(file.path(R_DIR_BOOT, "30_config_sch.R"))
suppressWarnings(suppressMessages({
  library(Seurat); library(data.table); library(ggplot2)
  library(sandwich); library(lmtest)
}))
msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")
hr <- function(x) cat("\n=========== ", x, " ===========\n", sep = "")

LADDER <- c(0.001, 0.0025, 0.005, 0.01, 0.02, 0.05, 0.10, 0.20)

srt <- readRDS(file.path(CACHE, "sch_scored.rds"))
md <- srt@meta.data
scores <- fread(file.path(TAB_DIR, "36_cnv_scores.tsv"))
## Drop the cut column written by step 36: this script recomputes a cut at every
## rung of the ladder, and leaving the old one in makes merge() produce cut.x /
## cut.y so that a bare `cut` silently resolves to base::cut().
if ("cut" %in% names(scores)) scores[, cut := NULL]
scores <- scores[cell %in% rownames(md)]

## index by match() rather than md[cell, ] -- explicit, and it fails loudly
## rather than silently recycling if a cell is missing
k <- match(scores$cell, rownames(md))
stopifnot(!anyNA(k))
scores[, region := md$region[k]]
## Run EVERY available cycling definition, not one.
##   phase           -- ours, Tirosh via Seurat on symbol-mapped counts
##   phase_filtered  -- ours, S list minus the MCM/PCNA/RRM inflators
##   CellCyclePhase  -- the authors', independent of our whole pipeline
## Earlier versions took the first available and that silently meant the
## authors' call every time -- an accident of vector order, not a decision.
## Ours are the cross-arm comparable ones (same lists and same scoring path as
## the Ivy GAP arm); theirs cannot inherit our mistakes. Both are worth having,
## and if they disagree that caps the claim.
PHASES <- intersect(c("phase", "phase_filtered", "CellCyclePhase"), colnames(md))
if (!length(PHASES)) stop("no cycling phase column found in sch_scored.rds")
msg("cycling definitions available: ", paste(PHASES, collapse = ", "))
if (!any(c("phase", "phase_filtered") %in% PHASES))
  message("NOTE: only the authors' CellCyclePhase is present. Step 37 may not ",
          "have completed -- rerun it so our own definitions exist too.")
only <- Sys.getenv("PHASE_COL", unset = "")
if (nzchar(only) && only %in% PHASES) PHASES <- only

out <- list()
for (PH in PHASES) {
scores[, cyc := as.integer(as.character(md[[PH]][k]) %in% c("S", "G2M"))]
for (fpr in LADDER) {
  ## `thr`, not `cut` -- base::cut() is a function and shadowing it produces a
  ## comparison against a closure rather than an error you can read
  cuts <- scores[group == "obs_lymphoid",
                 .(thr = as.numeric(quantile(cnv, 1 - fpr))), by = patient]
  d <- merge(scores, cuts, by = "patient")
  stopifnot("thr" %in% names(d))
  d[, mal := cnv > thr]
  dm <- d[mal == TRUE & region %in% REGIONS]

  per <- dm[, .(n = .N, k = sum(cyc)), by = .(patient, region)]
  per[, p := k / n]
  ok <- per[, .(both = sum(n >= MIN_CELLS)), by = patient][both == 2, patient]
  w <- dcast(per[patient %in% ok], patient ~ region, value.var = "p")
  delta <- if (nrow(w) && all(REGIONS %in% names(w)))
             w[[REGIONS[2]]] - w[[REGIONS[1]]] else numeric(0)

  ## expected false positives per region: the non-malignant cells scored in
  ## that region, times the FPR
  ## Expected false positives = FPR x the cells at risk of being one, i.e. the
  ## NON-malignant cells scored in that region. Approximated by (scored -
  ## called), which is conservative where prevalence is high.
  fp <- d[region %in% REGIONS,
          .(scored = .N, called = sum(mal)), by = region]
  fp[, exp_fp := round(fpr * pmax(scored - called, 0), 1)]
  fp[, ppv := round(pmax(called - exp_fp, 0) / pmax(called, 1), 3)]
  for (r in REGIONS) if (!r %in% fp$region)
    fp <- rbind(fp, data.table(region = r, scored = 0L, called = 0L,
                               exp_fp = 0, ppv = NA_real_))

  ## cluster-robust region OR, when there is anything to fit
  orv <- c(NA, NA, NA)
  if (length(ok) >= 2) {
    dd <- as.data.frame(dm[patient %in% ok])
    dd$region <- factor(dd$region, levels = REGIONS)
    m <- try(glm(cyc ~ region + patient, data = dd, family = binomial()), silent = TRUE)
    if (!inherits(m, "try-error")) {
      ct <- try(coeftest(m, vcov. = vcovCL(m, cluster = dd$patient)), silent = TRUE)
      if (!inherits(ct, "try-error")) {
        tm <- grep("^region", rownames(ct), value = TRUE)[1]
        orv <- c(exp(ct[tm, 1]), exp(ct[tm, 1] - 1.96 * ct[tm, 2]),
                 exp(ct[tm, 1] + 1.96 * ct[tm, 2]))
      }
    }
  }

  out[[paste(PH, fpr)]] <- data.frame(
    phase = PH, fpr = fpr,
    n_paired = length(ok),
    mal_center = sum(dm$region == "center"),
    mal_periph = sum(dm$region == "periphery"),
    ppv_center = fp$ppv[match("center", fp$region)],
    ppv_periph = fp$ppv[match("periphery", fp$region)],
    median_delta = if (length(delta)) round(median(delta), 4) else NA_real_,
    n_negative = if (length(delta)) sum(delta < 0) else NA_integer_,
    OR = round(orv[1], 3), OR_lo = round(orv[2], 3), OR_hi = round(orv[3], 3))
}
}
res <- do.call(rbind, out)

hr("regional effect across the malignant-threshold ladder")
print(res, row.names = FALSE)
write.table(res, file.path(TAB_DIR, "41_threshold_sensitivity.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

cat("\nHow to read this:\n",
    " * n_paired    -- how many patients the test actually has at that cut\n",
    " * ppv_periph  -- positive predictive value in the periphery. Watch it fall\n",
    "                  as the cut relaxes; every false positive is a normal,\n",
    "                  non-cycling cell added to the periphery malignant set\n",
    " * median_delta / OR -- the effect. If it is flat across the ladder the\n",
    "                  threshold did not make the finding. If it strengthens\n",
    "                  exactly as ppv_periph falls, the 'effect' IS the\n",
    "                  contamination, and that is the same dilution confound\n",
    "                  Ivy GAP died on, one resolution lower.\n", sep = "")

for (ph in unique(res$phase)) {
  rr <- res[res$phase == ph, ]
  if (sum(is.finite(rr$OR)) >= 3) {
    r <- cor(rr$ppv_periph, rr$OR, method = "spearman", use = "complete.obs")
    msg(ph, ": Spearman(ppv_periphery, region OR) = ", round(r, 3))
    if (is.finite(r) && r > 0.7)
      message("  the OR tracks periphery PPV -- treat any effect as ",
              "contamination-driven until shown otherwise")
  }
}

hr("do the cycling definitions agree?")
cmp <- reshape(res[, c("phase", "fpr", "OR")], idvar = "fpr",
               timevar = "phase", direction = "wide")
print(cmp, row.names = FALSE)
cat("\nIf the ORs differ materially between our phase calls and the authors',\n",
    "the regional conclusion depends on how 'cycling' was defined -- report the\n",
    "range across definitions rather than any single column.\n", sep = "")

p <- ggplot(res, aes(fpr, OR, colour = phase)) +
  geom_line() + geom_point(aes(size = n_paired)) +
  geom_errorbar(aes(ymin = OR_lo, ymax = OR_hi), width = .02, alpha = .5) +
  geom_hline(yintercept = 1, linetype = 2) +
  scale_x_log10() +
  labs(title = "Regional cycling odds ratio vs malignant-calling threshold",
       subtitle = paste0("Point size = paired patients available. Dashed = no effect.\n",
                         "A flat line means the threshold did not make the finding; ",
                         "a trend means it did."),
       x = "target false-positive rate (lymphocyte quantile)",
       y = "periphery vs center OR for cycling", colour = "cycling definition")
ggsave(file.path(FIG_DIR, "41_threshold_sensitivity.png"), p, width = 8, height = 5, dpi = 150)
msg("wrote ", file.path(FIG_DIR, "41_threshold_sensitivity.png"))

hr("high-confidence subset check")
cat("Restrict to cells well ABOVE each patient's own cut, where calls are nearly\n",
    "all true positives. If the direction survives there it is not contamination,\n",
    "at the cost of fewer cells.\n\n",
    "Two things this must get right, and an earlier version got wrong:\n",
    "  * the quantile has to be taken WITHIN patient. A pooled median cuts each\n",
    "    patient at a different point on their own CNV distribution, so it mixes\n",
    "    confidence with patient identity.\n",
    "  * it has to be conditional on being CALLED malignant. Otherwise the subset\n",
    "    can be larger than the malignant set for a patient whose cut is high,\n",
    "    which is the opposite of high-confidence.\n", sep = "")

HC_FPR <- as.numeric(Sys.getenv("HC_FPR", unset = "0.05"))
HC_Q   <- as.numeric(Sys.getenv("HC_Q",   unset = "0.5"))
cuts <- scores[group == "obs_lymphoid",
               .(thr = as.numeric(quantile(cnv, 1 - HC_FPR))), by = patient]
hi <- merge(scores[group != "obs_lymphoid" & region %in% REGIONS], cuts, by = "patient")
hi <- hi[cnv > thr]                                   # called malignant first
hi[, hi_thr := as.numeric(quantile(cnv, HC_Q)), by = patient]   # then within patient
hi <- hi[cnv > hi_thr]

per_hi <- rbindlist(lapply(PHASES, function(ph) {
  hi2 <- copy(hi)
  hi2[, cyc := as.integer(as.character(md[[ph]][match(cell, rownames(md))])
                          %in% c("S", "G2M"))]
  hi2[, .(phase = ph, n = .N, k = sum(cyc), p = round(mean(cyc), 4)),
      by = .(patient, region)]
}))[order(phase, patient, region)]
print(per_hi, row.names = FALSE)
write.table(per_hi, file.path(TAB_DIR, "41_high_confidence.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

w <- dcast(per_hi, phase + patient ~ region, value.var = c("n", "p"))
if (all(c("p_center", "p_periphery") %in% names(w))) {
  w[, delta := p_periphery - p_center]
  w[, usable := n_center >= MIN_CELLS & n_periphery >= MIN_CELLS]
  hr("per-patient delta in the high-confidence subset")
  print(w, row.names = FALSE)
  u <- w[usable == TRUE]
  for (ph in unique(u$phase)) {
    uu <- u[phase == ph]
    if (nrow(uu))
      msg(ph, ": usable patients ", nrow(uu), ", negative ", sum(uu$delta < 0),
          "/", nrow(uu), ", median delta ", round(median(uu$delta), 4))
  }
  cat("\nCompare these counts against the malignant counts from step 36. They\n",
      "should now be a strict SUBSET for every patient -- if any is larger, the\n",
      "conditioning above is not doing what it claims.\n", sep = "")
}
