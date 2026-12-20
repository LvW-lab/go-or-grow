# ============================================================
# 46_pooled_figures.R -- pooled (not per-patient) results, visualised.
#
# THE PRIMARY APPROACH, and why
#   malignant  = strict   two evidence sources, copy number AND the authors'
#                         expression annotation. The CNV-only set carries ~30%
#                         non-tumour cells at the periphery (all non-cycling),
#                         and the grid showed every large negative delta lives
#                         there and vanishes under strict. Leading with the
#                         contaminated set would report that artefact as biology.
#   cycling    = phase_filtered   Tirosh scored within the malignant compartment,
#                         minus the MCM/PCNA/RRM genes that inflate S in
#                         OPC/NPC-like cells -- which is most of this compartment.
#   rule       = S_or_G2M primary (more events), G2M_only reported alongside
#                         because it avoids the S problem entirely.
#   estimator  = Mantel-Haenszel odds ratio stratified by patient, with the
#                         CMH test. Pooling must condition on patient: 609
#                         contributes periphery cells and no center cells, so
#                         marginal pooling would put its whole baseline on the
#                         periphery side and report a patient effect as regional.
#
# HONESTY REQUIREMENT BAKED INTO THE FIGURES
#   Every panel is annotated with the number of PATIENTS contributing, not just
#   cells. Where that is 1, the p-value answers "do periphery and core differ
#   within this one tumour", not "do GBMs differ" -- a within-tumour question,
#   legitimate but not the hypothesis. The figures say so on their face so the
#   distinction cannot be lost between here and a slide deck.
# ============================================================
R_DIR_BOOT <- Sys.getenv("GOGROW_R", unset = "R")
source(file.path(R_DIR_BOOT, "30_config_sch.R"))
suppressWarnings(suppressMessages({
  library(Seurat); library(data.table); library(ggplot2); library(metafor)
}))
theme_set(theme_bw(base_size = 11))
msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")
hr  <- function(x) cat("\n=========== ", x, " ===========\n", sep = "")

PRIMARY_MAL   <- Sys.getenv("PRIMARY_MAL",   unset = "strict")
PRIMARY_PHASE <- Sys.getenv("PRIMARY_PHASE", unset = "phase_filtered")
## Which cycling rule the PRIMARY figure shows. One of:
##   "S_or_G2M"  any non-G1 cell. More events, but includes the S call, which
##               is inflated in OPC/NPC-like cells by MCM/PCNA/RRM expression --
##               and this compartment is mostly OPC/NPC-like.
##   "G2M_only"  mitotic cells only. Fewer events, but the one call where our
##               scoring and the authors' agree, and the closest analogue of a
##               Ki67-style mitotic index.
##   "both"      side by side (the old behaviour), for a supplement.
## Figures 1, 3 and 4 always show everything -- this governs figure 2 only.
PRIMARY_RULE  <- Sys.getenv("PRIMARY_RULE",  unset = "S_or_G2M")
if (!PRIMARY_RULE %in% c("S_or_G2M", "G2M_only", "both"))
  stop("PRIMARY_RULE must be one of: S_or_G2M, G2M_only, both -- got '",
       PRIMARY_RULE, "'")
MIN_CELLS     <- as.integer(Sys.getenv("MIN_CELLS", unset = as.character(MIN_CELLS)))

srt <- readRDS(file.path(CACHE, "sch_scored.rds"))
md  <- srt@meta.data
md  <- md[md$region %in% REGIONS, ]
md$region <- factor(md$region, levels = REGIONS)

MALIG <- list()
if ("malignant" %in% names(md))        MALIG$cnv_cd45 <- md$malignant %in% TRUE
if ("malignant_strict" %in% names(md)) MALIG$strict   <- md$malignant_strict %in% TRUE
if ("author_tumour" %in% names(md))    MALIG$author   <- md$author_tumour %in% TRUE
PHASES <- intersect(c("phase", "phase_filtered", "CellCyclePhase"), names(md))

## Validate the primary selections against what actually exists. A typo here
## would otherwise just skip figure 2 with a message that is easy to miss in a
## slurm log.
if (!PRIMARY_MAL %in% names(MALIG))
  stop("PRIMARY_MAL must be one of: ", paste(names(MALIG), collapse = ", "),
       " -- got '", PRIMARY_MAL, "'")
if (!PRIMARY_PHASE %in% PHASES)
  stop("PRIMARY_PHASE must be one of: ", paste(PHASES, collapse = ", "),
       " -- got '", PRIMARY_PHASE, "'")
msg("primary specification: ", PRIMARY_MAL, " / ", PRIMARY_PHASE, " / ", PRIMARY_RULE)

wilson <- function(k, n) {
  if (n == 0) return(c(NA, NA, NA))
  z <- 1.959964; p <- k / n; d <- 1 + z^2 / n
  c(p, ((p + z^2/(2*n)) - z*sqrt(p*(1-p)/n + z^2/(4*n^2)))/d,
       ((p + z^2/(2*n)) + z*sqrt(p*(1-p)/n + z^2/(4*n^2)))/d)
}

## ---- pooled estimate for one specification --------------------
pooled_fit <- function(mal, phase_col, rule) {
  d <- md[MALIG[[mal]], ]
  ph <- as.character(d[[phase_col]])
  d$cyc <- if (rule == "G2M_only") as.integer(ph == "G2M") else as.integer(ph %in% c("S", "G2M"))
  d <- d[!is.na(d$cyc), ]
  tb <- as.data.table(d)[, .(n = .N, k = sum(cyc)), by = .(patient, region)]
  ok <- intersect(tb[region == "center"    & n >= MIN_CELLS, patient],
                  tb[region == "periphery" & n >= MIN_CELLS, patient])
  tb <- tb[patient %in% ok]
  if (!length(ok)) return(NULL)
  cen <- tb[region == "center"][order(patient)]
  per <- tb[region == "periphery"][order(patient)]

  ## stratified 2 x 2 x patient
  arr <- array(0, dim = c(2, 2, length(ok)),
               dimnames = list(region = REGIONS, cyc = c("no", "yes"), patient = ok))
  for (j in seq_along(ok)) {
    arr["center", , j]    <- c(cen$n[j] - cen$k[j], cen$k[j])
    arr["periphery", , j] <- c(per$n[j] - per$k[j], per$k[j])
  }
  ## With one stratum the CMH test is just a test of one 2x2 table, and
  ## fisher.test is both exact and always defined; mantelhaen.test can fail on
  ## a degenerate single-stratum array. Use whichever is appropriate and record
  ## which, so the figure legend can say what the p-value is.
  if (length(ok) == 1) {
    tst <- try(fisher.test(arr[, , 1]), silent = TRUE)
    test_name <- "Fisher exact (single patient)"
  } else {
    tst <- try(mantelhaen.test(arr, exact = FALSE, correct = FALSE), silent = TRUE)
    test_name <- "Cochran-Mantel-Haenszel"
  }
  if (inherits(tst, "try-error")) {
    message("test failed for ", mal, "/", phase_col, "/", rule, ": ",
            conditionMessage(attr(tst, "condition")))
    tst <- list(estimate = NA, conf.int = c(NA, NA), p.value = NA_real_)
    test_name <- paste0(test_name, " [failed]")
  }
  mh <- try(rma.mh(measure = "OR", ai = per$k, bi = per$n - per$k,
                   ci = cen$k, di = cen$n - cen$k), silent = TRUE)
  or <- if (!inherits(mh, "try-error")) c(exp(mh$beta)[1], exp(mh$ci.lb), exp(mh$ci.ub))
        else c(unname(tst$estimate), tst$conf.int)

  ci_c <- wilson(sum(cen$k), sum(cen$n)); ci_p <- wilson(sum(per$k), sum(per$n))
  data.frame(malignant_def = mal, phase_def = phase_col, rule = rule,
             n_patients = length(ok),
             n_center = sum(cen$n), k_center = sum(cen$k),
             n_periph = sum(per$n), k_periph = sum(per$k),
             p_center = ci_c[1], c_lo = ci_c[2], c_hi = ci_c[3],
             p_periph = ci_p[1], p_lo = ci_p[2], p_hi = ci_p[3],
             OR = or[1], OR_lo = or[2], OR_hi = or[3],
             p_value = as.numeric(tst$p.value), test = test_name,
             row.names = NULL)
}

spec <- rbindlist(Filter(Negate(is.null), lapply(names(MALIG), function(m)
  rbindlist(lapply(PHASES, function(p)
    rbindlist(lapply(c("S_or_G2M", "G2M_only"), function(r) pooled_fit(m, p, r))))))))
spec[, label := paste(malignant_def, phase_def, rule, sep = " | ")]
## Significance from the CI is the more robust read here: the OR interval comes
## from the Mantel-Haenszel fit, the p-value from a separate test, and they can
## disagree slightly. Flag both.
spec[, sig := fifelse(is.na(OR_lo) | is.na(OR_hi), "n/a",
              fifelse(OR_lo > 1 | OR_hi < 1, "CI excludes 1", "CI includes 1"))]

hr("POOLED RESULTS -- all specifications")
print(spec[, .(malignant_def, phase_def, rule, n_patients,
               n_center, n_periph,
               p_center = round(p_center, 4), p_periph = round(p_periph, 4),
               OR = round(OR, 3), OR_lo = round(OR_lo, 3), OR_hi = round(OR_hi, 3),
               p_value = signif(p_value, 3), sig, test)], row.names = FALSE)

hr("THE COMPARISON THAT MATTERS: does the effect survive a clean malignant call?")
cmp <- dcast(spec, phase_def + rule ~ malignant_def, value.var = "OR")
print(cmp, row.names = FALSE)
cat("\nIf the odds ratio sits well below 1 under cnv_cd45 and returns to ~1\n",
    "under strict/author, the periphery 'deficit' was the non-tumour cells the\n",
    "CNV-only call let through -- oligodendrocytes, endothelium and smooth\n",
    "muscle, none of which cycle. That is a positive finding about how this\n",
    "artefact arises, not merely a null.\n", sep = "")
write.table(spec, file.path(TAB_DIR, "46_pooled_specifications.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

npat <- unique(spec$n_patients)
## Braces on both branches. A bare `if (x) a` followed by `else b` on the next
## line parses as two statements at top level, and Rscript evaluates a file
## statement by statement -- so everything above still runs and prints, then
## execution halts on the orphaned `else`. That is exactly how the tables
## appeared while every figure below was silently skipped.
CAVEAT <- if (all(npat <= 1)) {
  paste0("All estimates rest on ", max(npat),
         " patient with cells in both regions.\n",
         "P-values therefore compare cells within one tumour, not tumours.")
} else {
  paste0("Patients contributing: ", paste(sort(unique(npat)), collapse = "/"),
         ". Cells within a patient are not independent; treat p-values as ",
         "anticonservative.")
}

## ---- FIGURE 1: specification curve ---------------------------
## Every analytic choice on one axis. This is the honest alternative to
## reporting a single number: if the CIs all cross 1, no combination of
## defensible choices produces a regional difference.
p1 <- ggplot(spec, aes(x = OR, y = reorder(label, OR),
                       colour = malignant_def, shape = rule)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey40") +
  geom_errorbarh(aes(xmin = OR_lo, xmax = OR_hi), height = .25) +
  geom_point(size = 2.6) +
  scale_x_log10() +
  labs(title = "Cycling in periphery vs core, across every analytic choice",
       subtitle = paste0("Mantel-Haenszel OR, stratified by patient. Dashed line = no difference.\n",
                         CAVEAT),
       x = "odds ratio (periphery vs core)", y = NULL,
       colour = "malignant call", shape = "cycling rule")
ggsave(file.path(FIG_DIR, "46_fig1_specification_curve.png"), p1,
       width = 10, height = 6, dpi = 150)

## ---- FIGURE 2: the primary comparison ------------------------
prim <- spec[malignant_def == PRIMARY_MAL & phase_def == PRIMARY_PHASE]
if (PRIMARY_RULE != "both") prim <- prim[rule == PRIMARY_RULE]
msg("primary figure: ", PRIMARY_MAL, " / ", PRIMARY_PHASE, " / ", PRIMARY_RULE,
    "  (", nrow(prim), " panel(s))")
if (!nrow(prim))
  message("no pooled estimate exists for that combination -- no patient has ",
          MIN_CELLS, " cells in both regions under it. Figure 2 is skipped; ",
          "figure 1 still shows every specification that does have one.")
if (nrow(prim)) {
  pd <- rbindlist(lapply(seq_len(nrow(prim)), function(j) data.frame(
    rule = prim$rule[j],
    region = REGIONS,
    frac = c(prim$p_center[j], prim$p_periph[j]),
    lo = c(prim$c_lo[j], prim$p_lo[j]), hi = c(prim$c_hi[j], prim$p_hi[j]),
    n = c(prim$n_center[j], prim$n_periph[j]))))
  ann <- prim[, .(rule, lab = sprintf("OR %.2f (%.2f-%.2f), p = %s\n%d patient(s)",
                                      OR, OR_lo, OR_hi, signif(p_value, 2), n_patients))]
  p2 <- ggplot(pd, aes(region, frac, fill = region)) +
    geom_col(width = .6) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = .15) +
    geom_text(aes(label = paste0("n=", n), y = 0), vjust = -0.6, size = 3) +
    geom_text(data = ann, aes(x = 1.5, y = Inf, label = lab), inherit.aes = FALSE,
              vjust = 1.3, size = 3.2) +
    expand_limits(y = max(pd$hi, na.rm = TRUE) * 1.45) +
    labs(title = paste0("Primary analysis: ", PRIMARY_MAL, " malignant call, ",
                        PRIMARY_PHASE, ", ",
                        switch(PRIMARY_RULE,
                               S_or_G2M = "cells in S or G2M",
                               G2M_only = "cells in G2M (mitotic)",
                               "both cycling rules")),
         subtitle = paste0("Pooled across patients with cells in both regions; Wilson 95% CIs.\n",
                           CAVEAT),
         y = "fraction of malignant cells cycling", x = NULL) +
    theme(legend.position = "none")
  ## add the facet afterwards -- an inline `if ... else` inside a ggplot `+`
  ## chain parses badly across lines
  if (PRIMARY_RULE == "both") p2 <- p2 + facet_wrap(~rule)
  ggsave(file.path(FIG_DIR,
                   paste0("46_fig2_primary_", PRIMARY_MAL, "_",
                          PRIMARY_PHASE, "_", PRIMARY_RULE, ".png")),
         p2, width = if (PRIMARY_RULE == "both") 9 else 5.5, height = 5.5, dpi = 150)
}

## ---- FIGURE 3: full phase distributions ----------------------
## G1 / S / G2M side by side rather than a single "cycling" number, because
## collapsing to binary hides where any difference actually sits -- and S is
## the call we know is unreliable in OPC/NPC-like cells.
dist <- rbindlist(lapply(names(MALIG), function(m) {
  d <- md[MALIG[[m]], ]
  tb <- as.data.table(d)[, .(n = .N), by = .(patient, region)]
  ok <- intersect(tb[region == "center" & n >= MIN_CELLS, patient],
                  tb[region == "periphery" & n >= MIN_CELLS, patient])
  d <- d[d$patient %in% ok, ]
  rbindlist(lapply(PHASES, function(pc) {
    x <- as.data.table(data.frame(region = d$region, phase = as.character(d[[pc]])))
    x <- x[!is.na(phase)]
    x[, .(n = .N), by = .(region, phase)][, `:=`(malignant_def = m, phase_def = pc)]
  }))
}), fill = TRUE)
dist[, frac := n / sum(n), by = .(malignant_def, phase_def, region)]
dist[, phase := factor(phase, levels = c("G1", "S", "G2M"))]

tests <- dist[, {
  m <- matrix(0, 2, 3, dimnames = list(REGIONS, c("G1", "S", "G2M")))
  for (r in REGIONS) for (ph in c("G1", "S", "G2M")) {
    v <- n[region == r & phase == ph]; m[r, ph] <- if (length(v)) v else 0
  }
  ct <- suppressWarnings(try(chisq.test(m), silent = TRUE))
  .(p_chisq = if (inherits(ct, "try-error")) NA_real_ else ct$p.value,
    n_center = sum(m["center", ]), n_periph = sum(m["periphery", ]))
}, by = .(malignant_def, phase_def)]
tests[, lab := sprintf("chi2 p = %s\nn %d vs %d", signif(p_chisq, 2), n_center, n_periph)]

hr("PHASE DISTRIBUTION, center vs periphery, all approaches")
print(dcast(dist, malignant_def + phase_def + phase ~ region,
            value.var = "frac")[, lapply(.SD, function(x)
              if (is.numeric(x)) round(x, 4) else x)], row.names = FALSE)
write.table(dist, file.path(TAB_DIR, "46_phase_distributions.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
print(tests, row.names = FALSE)

p3 <- ggplot(dist, aes(region, frac, fill = phase)) +
  geom_col(width = .65) +
  geom_text(data = tests, aes(x = 1.5, y = 1.07, label = lab), inherit.aes = FALSE,
            size = 2.7) +
  facet_grid(malignant_def ~ phase_def) +
  expand_limits(y = 1.18) +
  labs(title = "Cell cycle phase distribution, core vs periphery",
       subtitle = paste0("Malignant definitions down, cycling definitions across. ",
                         "Chi-square on the 3x2 table.\n", CAVEAT),
       y = "proportion of malignant cells", x = NULL)
ggsave(file.path(FIG_DIR, "46_fig3_phase_distributions.png"), p3,
       width = 11, height = 7.5, dpi = 150)

## ---- FIGURE 4: per-phase fractions with CIs ------------------
pf <- copy(dist)
pf[, tot := sum(n), by = .(malignant_def, phase_def, region)]
pf[, c("est", "lo", "hi") := as.list(wilson(n, tot)), by = seq_len(nrow(pf))]
p4 <- ggplot(pf, aes(phase, est, fill = region)) +
  geom_col(position = position_dodge(.75), width = .68) +
  geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(.75), width = .18) +
  facet_grid(malignant_def ~ phase_def) +
  labs(title = "Phase fractions with 95% CIs, core vs periphery",
       subtitle = paste0("Same data as the stacked view, but each phase gets its own ",
                         "interval so\noverlap is visible. ", CAVEAT),
       y = "proportion of malignant cells", x = NULL)
ggsave(file.path(FIG_DIR, "46_fig4_phase_fractions.png"), p4,
       width = 11, height = 7.5, dpi = 150)

msg("figures written to ", FIG_DIR)
