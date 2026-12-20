# ============================================================
# 38_h1.R -- H1: P(cycling | malignant cell, region), center vs periphery.
#
# Four layers, weakest inference to strongest:
#   A  per-patient cycling fractions with Wilson intervals
#   B  paired across patients -- n is PATIENTS, not cells
#   C  logistic regression, patient fixed effects, SEs clustered on patient,
#      unadjusted / depth-adjusted / gene-detection-adjusted
#   D  Kitagawa decomposition: how much of any regional difference is a shift
#      in cell-state COMPOSITION versus a change in cycling WITHIN state
#
# (D) is why this dataset is worth the rebuild. "Fewer cycling cells at the
# periphery" and "the same kind of cell cycles less at the periphery" are
# different claims and only the second is go-or-grow. Ivy GAP could not
# separate them; no bulk or spot-level design can.
# ============================================================
R_DIR_BOOT <- Sys.getenv("GOGROW_R", unset = "R")
source(file.path(R_DIR_BOOT, "30_config_sch.R"))
suppressWarnings(suppressMessages({ library(Seurat); library(sandwich); library(lmtest) }))
msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")
hr <- function(x) cat("\n=========== ", x, " ===========\n", sep = "")

srt <- readRDS(file.path(CACHE, "sch_scored.rds"))
md <- srt@meta.data
md <- md[md$malignant & md$region %in% REGIONS, ]
msg("malignant cells in center/periphery: ", nrow(md))

wilson <- function(k, n, conf = .95) {
  if (n == 0) return(c(NA, NA, NA))
  z <- qnorm(1 - (1 - conf) / 2); p <- k / n; d <- 1 + z^2 / n
  c(p, ((p + z^2 / (2*n)) - z*sqrt(p*(1-p)/n + z^2/(4*n^2)))/d,
       ((p + z^2 / (2*n)) + z*sqrt(p*(1-p)/n + z^2/(4*n^2)))/d)
}

## hierarchical bootstrap: resample PATIENTS. Cell-level intervals treat
## thousands of cells as thousands of independent observations; there are five
## patients, and that is what governs how much this dataset can say.
boot_ci <- function(d, fn, n_boot = N_BOOT) {
  pats <- unique(d$patient); obs <- fn(d); out <- numeric(0)
  for (b in seq_len(n_boot)) {
    pick <- sample(pats, length(pats), replace = TRUE)
    rs <- do.call(rbind, lapply(pick, function(p) d[d$patient == p, ]))
    v <- tryCatch(fn(rs), error = function(e) NA_real_)
    out <- c(out, v)
  }
  out <- out[is.finite(out)]
  c(obs = obs, lo = unname(quantile(out, .025)), hi = unname(quantile(out, .975)))
}

PHASES <- intersect(c("CellCyclePhase", "phase", "phase_filtered"), colnames(md))
STATES <- intersect(c("neftel_state", "CellAnnotationFine"), colnames(md))

run_h1 <- function(phase_col, defn) {
  tag <- paste0(phase_col, "__", defn)
  hr(paste0("H1  [", tag, "]"))
  d <- md
  ph <- as.character(d[[phase_col]])
  d$cyc <- if (defn == "G2M_only") as.integer(ph == "G2M") else as.integer(ph %in% c("S", "G2M"))

  ## A. per patient
  per <- do.call(rbind, lapply(sort(unique(d$patient)), function(p)
    do.call(rbind, lapply(REGIONS, function(r) {
      g <- d[d$patient == p & d$region == r, ]
      ci <- wilson(sum(g$cyc), nrow(g))
      data.frame(patient = p, region = r, n_cells = nrow(g), n_cycling = sum(g$cyc),
                 p_cycling = ci[1], lo = ci[2], hi = ci[3])
    }))))
  print(per, row.names = FALSE)
  write.table(per, file.path(TAB_DIR, paste0("38_per_patient_", tag, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  thin <- per[per$n_cells < MIN_CELLS, ]
  if (nrow(thin)) { msg("below ", MIN_CELLS, " cells (no information):"); print(thin, row.names = FALSE) }

  ## B. paired across patients
  ok <- intersect(per$patient[per$region == "center"     & per$n_cells >= MIN_CELLS],
                  per$patient[per$region == "periphery"  & per$n_cells >= MIN_CELLS])
  if (length(ok) >= 2) {
    w <- reshape(per[per$patient %in% ok, c("patient", "region", "p_cycling")],
                 idvar = "patient", timevar = "region", direction = "wide")
    delta <- w$p_cycling.periphery - w$p_cycling.center
    msg("paired patients: ", length(ok), "  (", paste(ok, collapse = ", "), ")")
    msg("deltas (periphery - center): ", paste(sprintf("%+.4f", delta), collapse = "  "))
    msg("median ", sprintf("%+.4f", median(delta)), "   ",
        sum(delta < 0), "/", length(delta), " negative")
    cat("With n = ", length(ok), " a signed-rank test cannot reach a useful p.\n",
        "Report the deltas and the sign concordance; a p here would be theatre.\n", sep = "")
  } else msg("fewer than 2 patients clear the cell-count floor in both regions")

  ## C. logistic regression, cluster-robust on patient
  d2 <- d[d$patient %in% ok, ]
  if (length(unique(d2$region)) == 2 && length(ok) >= 2) {
    forms <- list(unadjusted = cyc ~ region + patient,
                  depth      = cyc ~ region + patient + log_depth,
                  genes      = cyc ~ region + patient + log_genes)
    res <- do.call(rbind, lapply(names(forms), function(nm) {
      m <- glm(forms[[nm]], data = d2, family = binomial())
      V <- sandwich::vcovCL(m, cluster = d2$patient)
      ct <- lmtest::coeftest(m, vcov. = V)
      tm <- grep("^region", rownames(ct), value = TRUE)[1]
      est <- ct[tm, 1]; se <- ct[tm, 2]
      data.frame(model = nm, term = tm, logOR = round(est, 4),
                 OR = round(exp(est), 3),
                 lo = round(exp(est - 1.96 * se), 3),
                 hi = round(exp(est + 1.96 * se), 3),
                 p = signif(ct[tm, 4], 3))
    }))
    print(res, row.names = FALSE)
    write.table(res, file.path(TAB_DIR, paste0("38_logit_", tag, ".tsv")),
                sep = "\t", quote = FALSE, row.names = FALSE)
    cat("\nSEs clustered on patient. Without that, a few thousand cells from five\n",
        "patients give intervals several times too narrow -- which is what a\n",
        "pooled chi-square or two-proportion z-test on these data reports.\n", sep = "")
  }

  ## D. Kitagawa decomposition
  for (sc in STATES) {
    if (!length(ok)) next
    dd <- d[d$patient %in% ok & !is.na(d[[sc]]), ]
    if (!nrow(dd)) next
    hr(paste0("D. composition vs within-state, by ", sc, "  [", tag, "]"))
    decomp <- function(f, which) {
      cc <- f[f$region == "center", ]; pp <- f[f$region == "periphery", ]
      sts <- sort(unique(f[[sc]]))
      wc <- sapply(sts, function(s) mean(cc[[sc]] == s))
      wp <- sapply(sts, function(s) mean(pp[[sc]] == s))
      rc <- sapply(sts, function(s) { v <- cc$cyc[cc[[sc]] == s]; if (!length(v)) 0 else mean(v) })
      rp <- sapply(sts, function(s) { v <- pp$cyc[pp[[sc]] == s]; if (!length(v)) 0 else mean(v) })
      switch(which,
             total = sum(wp * rp) - sum(wc * rc),
             composition = sum((wp - wc) * rc),
             within = sum(wp * (rp - rc)))
    }
    for (w in c("total", "composition", "within")) {
      r <- boot_ci(dd, function(f) decomp(f, w))
      msg(sprintf("%-12s %+.4f   95%% CI [%+.4f, %+.4f]", w, r[1], r[2], r[3]))
    }
    cat("\nRead the WITHIN term: the same kind of malignant cell cycling less at\n",
        "the periphery. That is go-or-grow. The composition term is real biology\n",
        "too, but it says the periphery holds a different mix of states -- a\n",
        "different claim, and the one a bulk design would have misreported as\n",
        "the first. CIs come from resampling patients, so they widen with the\n",
        "number of patients rather than the number of cells.\n", sep = "")
  }
}

for (pc in PHASES) for (dfn in c("G2M_only", "S_or_G2M")) run_h1(pc, dfn)

hr("reading order")
cat("1. per-patient cell counts -- test or description?\n",
    "2. sign concordance across patients\n",
    "3. depth-adjusted OR vs unadjusted -- does it survive the depth gap?\n",
    "4. WITHIN-state term -- go-or-grow, or a state-composition shift?\n",
    "Disagreement across the three phase definitions caps the claim; report the\n",
    "range rather than the most favourable one.\n", sep = "")
