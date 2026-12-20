# ============================================================
# 14_darmanis_h1.R
#
# H1: P(cycling | malignant cell, region). Core vs periphery.
#
# This is the Ivy GAP question asked where dilution cannot answer it. The
# comparison to keep in view: Ivy GAP's regional coefficient went -1.33 -> -0.02
# on purity adjustment. If the per-malignant-cell estimate here also lands near
# zero, two independent designs agree and that is the result.
#
# n = 4 patients. This is a PILOT. Report effect sizes with intervals; do not
# let a cell-level p-value do the arguing.
# ============================================================

R_DIR_BOOT <- Sys.getenv("GOGROW_R", unset = "R")
source(file.path(R_DIR_BOOT, "00_config_sc.R"))
source(file.path(R_DIR_BOOT, "utils_sc.R"))

suppressWarnings(suppressMessages(library(Seurat)))
srt <- readRDS(file.path(CACHE, "darmanis_scored.rds"))
md  <- srt@meta.data

run_h1 <- function(md, mal_col, cut, label) {
  hr(paste0("H1 -- malignant=", mal_col, ", cycling cut=", cut, "  [", label, "]"))
  d <- md[md[[mal_col]], ]
  ## H1 is core vs periphery. 'distant' is a control, not a gradient endpoint --
  ## folding it in would answer a different question and inflate the contrast.
  d <- d[d$region %in% c("core", "periphery"), ]
  d$cyc <- d$cc_max > cut
  d$region <- factor(d$region, levels = c("core", "periphery"))

  ## --- per-patient proportions, the honest unit of replication ---
  tab <- do.call(rbind, lapply(sort(unique(d$patient)), function(p) {
    do.call(rbind, lapply(levels(d$region), function(r) {
      k <- sum(d$patient == p & d$region == r & d$cyc)
      n <- sum(d$patient == p & d$region == r)
      ci <- wilson_ci(k, n)
      data.frame(patient = p, region = r, n_cells = n, n_cycling = k,
                 p_cycling = unname(ci["est"]),
                 lo = unname(ci["lo"]), hi = unname(ci["hi"]))
    }))
  }))
  print(tab, row.names = FALSE)
  save_table(tab, paste0("h1_per_patient_", label))

  ## Patients with too few malignant cells in a region contribute nothing.
  ## Say which, rather than letting them dilute the estimate silently.
  thin <- tab[tab$n_cells < 20, ]
  if (nrow(thin)) {
    message("NOTE: these patient/region cells have <20 malignant cells and ",
            "carry almost no information:")
    print(thin, row.names = FALSE)
  }

  w <- reshape(tab[, c("patient", "region", "p_cycling", "n_cells")],
               idvar = "patient", timevar = "region", direction = "wide")
  w <- w[stats::complete.cases(w), ]
  if (nrow(w) >= 2) {
    delta <- w$p_cycling.periphery - w$p_cycling.core
    msg("paired patients: ", nrow(w))
    msg("per-patient delta (periphery - core): ",
        paste(sprintf("%+.3f", delta), collapse = "  "))
    msg("median delta: ", sprintf("%+.4f", median(delta)),
        "   sign concordance: ", sum(delta < 0), "/", length(delta), " negative")
    ## With n<=4 a signed-rank test cannot reach any useful p. Report the
    ## concordance and the deltas instead; a p here would be theatre.
    if (nrow(w) >= 6) print(wilcox.test(delta))
  } else {
    message("fewer than 2 patients have malignant cells in BOTH regions -- ",
            "the paired test is not available in this dataset.")
  }

  ## --- cell-level GLM, patient as FIXED effect ---
  ## n=4 patients is far too few for a random intercept; fixed effects absorb
  ## between-patient composition without pretending to estimate a variance.
  if (length(unique(d$patient)) > 1 && length(unique(d$region)) > 1) {
    f_un  <- cyc ~ region + patient
    f_adj <- cyc ~ region + patient + log_nfeat
    m_un  <- glm(f_un,  data = d, family = binomial())
    m_adj <- glm(f_adj, data = d, family = binomial())

    show_or <- function(m, nm) {
      co <- summary(m)$coefficients
      rn <- grep("^region", rownames(co), value = TRUE)
      ci <- suppressMessages(confint(m, parm = rn))
      cat("\n", nm, "\n", sep = "")
      print(data.frame(term = rn,
                       logOR = round(co[rn, 1], 4),
                       SE    = round(co[rn, 2], 4),
                       OR    = round(exp(co[rn, 1]), 3),
                       lo    = round(exp(ci[1]), 3),
                       hi    = round(exp(ci[2]), 3),
                       row.names = NULL))
    }
    show_or(m_un,  "-- region OR, patient-adjusted --")
    show_or(m_adj, "-- region OR, patient + sequencing depth adjusted --")

    ## Spike-in adjusted: ERCC ratio is not derived from the expression vector,
    ## so unlike the Ivy GAP purity proxy it cannot quietly absorb the biology.
    if ("log_ercc" %in% names(d) && sum(is.finite(d$log_ercc)) > 0.9 * nrow(d)) {
      m_erc <- glm(cyc ~ region + patient + log_nfeat + log_ercc,
                   data = d, family = binomial())
      show_or(m_erc, "-- region OR, + spike-in RNA content adjusted --")
    }
    cat("\nDepth adjustment is the single most important covariate here: a\n",
        "cycling call is a threshold on a score built from detected genes.\n", sep = "")
  }
  invisible(tab)
}

## primary
run_h1(md, "malignant", CYCLING_CUT, "cnv_primary")

## sensitivity: published labels instead of CNV calls (only if they exist --
## this release may carry cluster numbers rather than cell-type names)
if (!all(is.na(md$malignant_pub)) && sum(md$malignant_pub, na.rm = TRUE) > 0) {
  run_h1(md, "malignant_pub", CYCLING_CUT, "published_label")
} else {
  message("no published malignant label in this release -- skipping that arm. ",
          "The inferCNV call is then the ONLY malignant definition, so step 12's ",
          "threshold choice carries more weight than planned. Report it explicitly.")
}

## sensitivity: restrict to the panning strategies present in BOTH regions.
## Selection is an experimental intervention, not a passive covariate -- if the
## panning mix differs by region, the unrestricted comparison is between two
## different experiments.
if ("selection" %in% names(md)) {
  d <- md[md$malignant, ]
  tb <- table(d$selection, d$region)
  shared <- rownames(tb)[apply(tb, 1, function(x) all(x >= 10))]
  hr("selection x region among malignant cells")
  print(tb)
  msg("selections with >=10 malignant cells in BOTH regions: ",
      if (length(shared)) paste(shared, collapse = ", ") else "NONE")
  if (length(shared)) {
    run_h1(md[md$selection %in% shared, ], "malignant", CYCLING_CUT, "shared_selection")
  } else {
    message("No panning strategy is represented in both regions with enough ",
            "malignant cells. H1 then compares cells collected under different ",
            "selection regimes and cannot be separated from that difference.")
  }
}

## sensitivity: cycling threshold sweep
for (ct in setdiff(CYCLING_CUT_SWEEP, CYCLING_CUT))
  run_h1(md, "malignant", ct, paste0("cut", gsub("\\.", "", as.character(ct))))

## ---- distant region: negative control -----------------------
if ("distant" %in% md$region) {
  hr("DISTANT region -- malignant-caller sanity check")
  dd <- md[md$region == "distant", ]
  msg("cells in distant tissue: ", nrow(dd))
  msg("called malignant: ", sum(dd$malignant), " (",
      round(100 * mean(dd$malignant), 1), "%)")
  print(table(dd$patient, dd$malignant))
  cat("\nExpectation: near zero. Distant tissue should contain few or no cells\n",
      "carrying +7/-10. A substantial malignant fraction here means the CNV\n",
      "threshold is over-calling, and the periphery malignant set -- the one H1\n",
      "depends on -- is then contaminated with normal cells in exactly the way\n",
      "single-cell resolution was supposed to prevent.\n", sep = "")
  if (sum(dd$malignant) > 0.1 * nrow(dd))
    message("WARNING: >10% of distant cells called malignant. Treat H1 as ",
            "uninterpretable until the threshold is revisited.")
  if (nrow(dd) > 20) {
    dd$cyc <- dd$cc_max > CYCLING_CUT
    msg("cycling fraction among distant NON-malignant cells: ",
        round(mean(dd$cyc[!dd$malignant]), 4),
        "  -- a floor for what the cycling call reports on normal brain")
  }
}

## ---- continuous version: no threshold at all ----------------
hr("continuous cc_max, malignant cells only (threshold-free)")
d <- md[md$malignant & md$region %in% c("core", "periphery"), ]
print(aggregate(cbind(cc_max, S.Score, G2M.Score, PROLIF, HYPOXIA) ~ region + patient,
                data = d, FUN = median), row.names = FALSE)
m <- lm(cc_max ~ region + patient + log_nfeat, data = d)
print(summary(m)$coefficients[grep("^region", rownames(summary(m)$coefficients)), ,
                              drop = FALSE])

## ---- what could this pilot have detected? -------------------
hr("PRECISION, stated up front")
d$cyc <- d$cc_max > CYCLING_CUT
n_core <- sum(d$region == "core"); n_per <- sum(d$region == "periphery")
p0 <- mean(d$cyc[d$region == "core"])
msg("malignant cells: core ", n_core, ", periphery ", n_per)
msg("core cycling fraction: ", round(p0, 4))
if (n_per > 0 && n_core > 0) {
  se <- sqrt(p0 * (1 - p0) * (1 / n_core + 1 / n_per))
  msg("SE of the difference in proportions (cells as independent): ", round(se, 4))
  msg("smallest difference detectable at 80% power: ", round(2.8 * se, 4))
  cat("\nThat SE treats cells as independent, which they are not -- cells cluster\n",
      "within patients. The patient-level interval above is the honest one and\n",
      "will be several times wider. Quote both.\n", sep = "")
}
mem_note()
