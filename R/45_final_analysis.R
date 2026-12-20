# ============================================================
# 45_final_analysis.R -- the final H1 analysis, run for every combination of
#                        malignant definition x cycling definition.
#
# MALIGNANT DEFINITIONS (rows)
#   cnv_cd45  CNV call restricted to the CD45- compartment. The lymphocyte
#             controls set the threshold and are then excluded -- they are
#             calibration cells, not candidates.
#   strict    cnv_cd45 AND the authors' "tumor cells" annotation. Two
#             orthogonal lines of evidence (copy number, expression
#             clustering). Highest precision, fewest cells. LEAD WITH THIS.
#   author    the authors' annotation alone, ignoring CNV. Included so the
#             answer can be checked without our CNV pipeline in the loop.
#
# CYCLING DEFINITIONS (columns)
#   phase           ours, Tirosh via Seurat, scored WITHIN the malignant
#                   compartment
#   phase_filtered  ours, minus the MCM/PCNA/RRM genes that inflate S in
#                   OPC/NPC-like cells
#   CellCyclePhase  the authors', independent of our whole pipeline
#   x {S_or_G2M, G2M_only}  -- G2M_only avoids the S-phase inflation entirely
#                              and is the closest analogue of a mitotic index
#
# Nothing here picks a winner. If the answer is stable across the grid, say so
# and quote the range. If it moves, the analytic choice IS the finding and no
# single number should be reported as the result.
# ============================================================
R_DIR_BOOT <- Sys.getenv("GOGROW_R", unset = "R")
source(file.path(R_DIR_BOOT, "30_config_sch.R"))
suppressWarnings(suppressMessages({
  library(Seurat); library(data.table); library(sandwich); library(lmtest)
  library(metafor); library(ggplot2)
}))
msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")
hr  <- function(x) cat("\n=========== ", x, " ===========\n", sep = "")

srt <- readRDS(file.path(CACHE, "sch_scored.rds"))
md  <- srt@meta.data
md  <- md[md$region %in% REGIONS, ]
md$region <- factor(md$region, levels = REGIONS)
msg("cells in center/periphery: ", nrow(md))

wilson <- function(k, n, conf = .95) {
  if (n == 0) return(c(NA, NA, NA))
  z <- qnorm(1 - (1 - conf) / 2); p <- k / n; d <- 1 + z^2 / n
  c(p, ((p + z^2/(2*n)) - z*sqrt(p*(1-p)/n + z^2/(4*n^2)))/d,
       ((p + z^2/(2*n)) + z*sqrt(p*(1-p)/n + z^2/(4*n^2)))/d)
}

## ---- definitions ---------------------------------------------
MALIG <- list()
if ("malignant" %in% names(md))        MALIG$cnv_cd45 <- md$malignant %in% TRUE
if ("malignant_strict" %in% names(md)) MALIG$strict   <- md$malignant_strict %in% TRUE
if ("author_tumour" %in% names(md))    MALIG$author   <- md$author_tumour %in% TRUE
stopifnot(length(MALIG) > 0)

PHASES <- intersect(c("phase", "phase_filtered", "CellCyclePhase"), names(md))
if (!length(PHASES)) stop("no cycling phase column in sch_scored.rds -- rerun 37")
msg("malignant definitions: ", paste(names(MALIG), collapse = ", "))
msg("cycling definitions:   ", paste(PHASES, collapse = ", "))

MIN_CELLS <- as.integer(Sys.getenv("MIN_CELLS", unset = as.character(MIN_CELLS)))
msg("minimum cells per patient/region for the paired test: ", MIN_CELLS)

DEPTH <- if ("log_genes" %in% names(md)) "log_genes" else "log_depth"
msg("depth covariate: ", DEPTH,
    "  (genes detected is scale-invariant, which matters because the matrix is ",
    "ambient-corrected rather than raw counts)")

## ---- one cell of the grid ------------------------------------
run_cell <- function(mal_name, phase_col, cyc_def) {
  tag <- paste(mal_name, phase_col, cyc_def, sep = "__")
  d <- md[MALIG[[mal_name]], ]
  ph <- as.character(d[[phase_col]])
  d$cyc <- if (cyc_def == "G2M_only") as.integer(ph == "G2M")
           else as.integer(ph %in% c("S", "G2M"))
  d <- d[!is.na(d$cyc), ]

  per <- do.call(rbind, lapply(sort(unique(d$patient)), function(p)
    do.call(rbind, lapply(REGIONS, function(r) {
      g <- d[d$patient == p & d$region == r, ]
      ci <- wilson(sum(g$cyc), nrow(g))
      data.frame(malignant_def = mal_name, phase_def = phase_col, cycling = cyc_def,
                 patient = p, region = r, n = nrow(g), k = sum(g$cyc),
                 p_cyc = ci[1], lo = ci[2], hi = ci[3])
    }))))

  ok <- intersect(per$patient[per$region == "center"    & per$n >= MIN_CELLS],
                  per$patient[per$region == "periphery" & per$n >= MIN_CELLS])
  w <- per[per$patient %in% ok, ]
  delta <- if (length(ok)) {
    cw <- w$p_cyc[w$region == "center"][order(w$patient[w$region == "center"])]
    pw <- w$p_cyc[w$region == "periphery"][order(w$patient[w$region == "periphery"])]
    pw - cw
  } else numeric(0)

  ## cluster-robust logistic regression, patient fixed effects
  or <- setNames(rep(NA_real_, 6), c("OR_un","lo_un","hi_un","OR_adj","lo_adj","hi_adj"))
  if (length(ok) >= 2) {
    dd <- d[d$patient %in% ok, ]
    for (k2 in c("un", "adj")) {
      f <- if (k2 == "un") cyc ~ region + patient
           else as.formula(paste("cyc ~ region + patient +", DEPTH))
      m <- try(glm(f, data = dd, family = binomial()), silent = TRUE)
      if (inherits(m, "try-error")) next
      ct <- try(coeftest(m, vcov. = vcovCL(m, cluster = dd$patient)), silent = TRUE)
      if (inherits(ct, "try-error")) next
      tm <- grep("^region", rownames(ct), value = TRUE)[1]
      e <- ct[tm, 1]; se <- ct[tm, 2]
      or[paste0(c("OR_","lo_","hi_"), k2)] <-
        c(exp(e), exp(e - 1.96 * se), exp(e + 1.96 * se))
    }
  }

  ## random-effects meta-analysis, patients as studies
  meta <- setNames(rep(NA_real_, 7),
                   c("pool_OR","pool_lo","pool_hi","pi_lo","pi_hi","I2","Qp"))
  fit <- NULL
  if (length(ok) >= 2) {
    ww <- w[order(w$patient), ]
    cen <- ww[ww$region == "center", ]; per2 <- ww[ww$region == "periphery", ]
    es <- try(escalc(measure = "OR",
                     ai = per2$k, bi = per2$n - per2$k,
                     ci = cen$k,  di = cen$n - cen$k,
                     add = 0.5, to = "only0"), silent = TRUE)
    if (!inherits(es, "try-error")) {
      es$patient <- cen$patient
      fit <- try(rma(yi, vi, data = es, method = "REML"), silent = TRUE)
      if (!inherits(fit, "try-error")) {
        pr <- predict(fit)
        meta[] <- c(exp(fit$b)[1], exp(fit$ci.lb), exp(fit$ci.ub),
                    exp(pr$pi.lb), exp(pr$pi.ub), fit$I2, fit$QEp)
      } else fit <- NULL
    }
  }

  ## ---- pooled (marginal) comparison -------------------------
  ## Three versions, because they answer different questions and the gap
  ## between them is itself informative.
  ##   naive     every cell, ignoring patient. Contaminated by composition: a
  ##             patient contributing only periphery cells puts their whole
  ##             baseline on the periphery side of the comparison.
  ##   paired    the same pooling but restricted to patients present in BOTH
  ##             regions, which removes that particular distortion.
  ##   MH        Mantel-Haenszel, stratified by patient -- the correct pooled
  ##             estimate, and the one to quote.
  pooled <- function(frame) {
    cc <- frame[frame$region == "center", ]; pp <- frame[frame$region == "periphery", ]
    c(n_c = nrow(cc), p_c = if (nrow(cc)) mean(cc$cyc) else NA_real_,
      n_p = nrow(pp), p_p = if (nrow(pp)) mean(pp$cyc) else NA_real_)
  }
  nv <- pooled(d)
  pr <- if (length(ok)) pooled(d[d$patient %in% ok, ]) else rep(NA_real_, 4)
  mh_or <- mh_lo <- mh_hi <- NA_real_
  if (length(ok) >= 1) {
    ww <- per[per$patient %in% ok, ]
    cen <- ww[ww$region == "center", ]; pe <- ww[ww$region == "periphery", ]
    cen <- cen[order(cen$patient), ]; pe <- pe[order(pe$patient), ]
    fit_mh <- try(rma.mh(measure = "OR",
                         ai = pe$k,  bi = pe$n - pe$k,
                         ci = cen$k, di = cen$n - cen$k), silent = TRUE)
    if (!inherits(fit_mh, "try-error"))
      mh_or <- c(exp(fit_mh$beta), exp(fit_mh$ci.lb), exp(fit_mh$ci.ub))[1]
      mh_lo <- if (!inherits(fit_mh, "try-error")) exp(fit_mh$ci.lb) else NA_real_
      mh_hi <- if (!inherits(fit_mh, "try-error")) exp(fit_mh$ci.ub) else NA_real_
  }

  list(per = per, tag = tag, fit = fit,
       pooled = data.frame(
         malignant_def = mal_name, phase_def = phase_col, cycling = cyc_def,
         patients_all = length(unique(d$patient)),
         patients_paired = length(ok),
         naive_n_center = nv["n_c"], naive_p_center = round(nv["p_c"], 4),
         naive_n_periph = nv["n_p"], naive_p_periph = round(nv["p_p"], 4),
         naive_diff = round(nv["p_p"] - nv["p_c"], 4),
         paired_p_center = round(pr["p_c"], 4),
         paired_p_periph = round(pr["p_p"], 4),
         paired_diff = round(pr["p_p"] - pr["p_c"], 4),
         MH_OR = round(mh_or, 3), MH_lo = round(mh_lo, 3), MH_hi = round(mh_hi, 3),
         row.names = NULL),
       summary = data.frame(
         malignant_def = mal_name, phase_def = phase_col, cycling = cyc_def,
         n_paired = length(ok),
         n_center = sum(d$region == "center"), n_periph = sum(d$region == "periphery"),
         median_delta = if (length(delta)) round(median(delta), 4) else NA_real_,
         n_negative = if (length(delta)) sum(delta < 0) else NA_integer_,
         OR_unadj = round(or["OR_un"], 3),
         OR_adj = round(or["OR_adj"], 3),
         adj_lo = round(or["lo_adj"], 3), adj_hi = round(or["hi_adj"], 3),
         pooled_OR = round(meta["pool_OR"], 3),
         pool_lo = round(meta["pool_lo"], 3), pool_hi = round(meta["pool_hi"], 3),
         PI_lo = round(meta["pi_lo"], 3), PI_hi = round(meta["pi_hi"], 3),
         I2 = round(meta["I2"], 1), Q_p = signif(meta["Qp"], 3),
         row.names = NULL))
}

## ---- run the grid --------------------------------------------
res <- list(); pers <- list(); pools <- list()
for (mn in names(MALIG))
  for (pc in PHASES)
    for (cd in c("S_or_G2M", "G2M_only")) {
      out <- run_cell(mn, pc, cd)
      res[[out$tag]]   <- out$summary
      pers[[out$tag]]  <- out$per
      pools[[out$tag]] <- out$pooled
      if (!is.null(out$fit) && mn == "strict") {
        png(file.path(FIG_DIR, paste0("45_forest_", out$tag, ".png")),
            width = 900, height = 450)
        forest(out$fit, slab = sort(unique(out$per$patient[
                 out$per$patient %in% out$fit$slab])),
               atransf = exp, refline = 0,
               xlab = "OR, periphery vs center (cycling)",
               mlab = sprintf("RE model (I2 = %.0f%%)", out$fit$I2))
        dev.off()
      }
    }
summ <- rbindlist(res); perall <- rbindlist(pers); poolall <- rbindlist(pools)

hr("PER-PATIENT CYCLING FRACTIONS (all definitions)")
print(perall[order(malignant_def, phase_def, cycling, patient, region),
             .(malignant_def, phase_def, cycling, patient, region, n, k,
               p_cyc = round(p_cyc, 4), lo = round(lo, 3), hi = round(hi, 3))],
      row.names = FALSE)
write.table(perall, file.path(TAB_DIR, "45_per_patient_all.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

hr("POOLED COMPARISON -- descriptive, read with the caveat below")
print(poolall, row.names = FALSE)
write.table(poolall, file.path(TAB_DIR, "45_pooled_comparison.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
cat("\nnaive_*   pools every cell and ignores patient. In this cohort patient 609\n",
    "          contributes periphery cells and NO center cells, so its baseline\n",
    "          lands entirely on the periphery side -- a patient effect read as\n",
    "          a regional one. Never quote this as the result.\n",
    "paired_*  the same pooling, restricted to patients present in both regions.\n",
    "MH_OR     Mantel-Haenszel, stratified by patient. This is the correct\n",
    "          pooled estimate. With one qualifying patient it reduces to that\n",
    "          patient, which is exactly the point: pooling cannot create\n",
    "          patient-level evidence that the cohort does not contain.\n",
    "The gap between naive_diff and paired_diff measures how much composition\n",
    "alone moves the answer -- worth reporting as a cautionary number.\n", sep = "")

hr("SUMMARY GRID -- the result table")
print(summ, row.names = FALSE)
write.table(summ, file.path(TAB_DIR, "45_summary_grid.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

hr("how to read the grid")
cat(
" n_paired      patients with >= ", MIN_CELLS, " cells in BOTH regions. Where this is\n",
"               0 or 1 there is no test, only a description -- read nothing\n",
"               else on that row.\n",
" median_delta  periphery minus center cycling fraction, per patient. Sign\n",
"               concordance (n_negative) matters more than magnitude at n<=4.\n",
" OR_unadj/adj  cluster-robust on patient. The gap between them is the share\n",
"               of any effect attributable to the depth difference between\n",
"               regions.\n",
" pooled_OR     random-effects across patients. PI_lo/PI_hi is the PREDICTION\n",
"               interval -- what the next patient would show, and the honest\n",
"               summary when patients disagree.\n",
" I2 / Q_p      heterogeneity. High I2 with pooled_OR near 1 does NOT mean 'no\n",
"               effect'; it means the patients disagree, which is a stronger\n",
"               and more interesting claim than a null.\n\n",
"Read DOWN the malignant_def blocks first. 'strict' is the set whose periphery\n",
"cells are actually tumour cells; 'cnv_cd45' still carries roughly a third\n",
"non-tumour cells at the periphery, all of them non-cycling, which biases its\n",
"OR downward. If cnv_cd45 shows a deficit and strict does not, the deficit was\n",
"the contamination.\n\n",
"Then read ACROSS the cycling definitions. G2M_only is the cleanest -- the S\n",
"call is where the MCM/PCNA/RRM inflation lives and this compartment is mostly\n",
"NPC/OPC-like. If S_or_G2M and G2M_only disagree, trust G2M_only and say why.\n",
sep = "")

hr("STABILITY across the grid")
st <- summ[n_paired >= 2]
if (nrow(st)) {
  msg("rows with a real test: ", nrow(st), " of ", nrow(summ))
  msg("pooled OR range: ", round(min(st$pooled_OR, na.rm = TRUE), 3), " to ",
      round(max(st$pooled_OR, na.rm = TRUE), 3))
  msg("rows whose 95% CI excludes 1: ",
      sum(st$pool_lo > 1 | st$pool_hi < 1, na.rm = TRUE), " of ", nrow(st))
  cat("\nIf that count is 0, no combination of analytic choices produces a\n",
      "regional cycling difference distinguishable from none -- which is a\n",
      "result, and a robust one, because it survived every choice we could\n",
      "have made differently.\n", sep = "")
} else {
  msg("NO row has >= 2 paired patients.")
  cat("H1 is not testable in this cohort under any definition. That is the\n",
      "finding: report the per-patient table and the reason (periphery malignant\n",
      "cells are too few once the call is made precise), and let the in situ arm\n",
      "answer the regional question.\n", sep = "")
}
