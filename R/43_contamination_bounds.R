# ============================================================
# 43_contamination_bounds.R
#
# The threshold ladder showed the bind plainly: periphery PPV is ~0.97 where
# only one patient qualifies, and ~0.52 where four do. So every multi-patient
# estimate rests on a periphery malignant set that is roughly half normal
# cells -- and normal cells do not cycle, so the contamination pushes the
# periphery cycling fraction DOWN and the region OR toward "deficit".
#
# That is a known bias with a known sign, which means it can be bounded rather
# than merely lamented. If p_obs is the observed cycling fraction among called
# cells, PPV the fraction of them truly malignant, and p_c the cycling fraction
# of the contaminating normal cells, then
#
#     p_obs = PPV * p_true + (1 - PPV) * p_c        =>
#     p_true = (p_obs - (1 - PPV) * p_c) / PPV
#
# This is a BOUNDING exercise, not a point estimate. p_c is estimated from
# CD45- cells below the cut, which themselves contain some true malignant cells
# -- so p_c is biased upward, and the correction is therefore conservative
# (it under-corrects). Report it as a direction-of-bias argument: if the
# uncorrected OR already fails to show a deficit, correcting can only move it
# further from one.
# ============================================================
R_DIR_BOOT <- Sys.getenv("GOGROW_R", unset = "R")
source(file.path(R_DIR_BOOT, "30_config_sch.R"))
suppressWarnings(suppressMessages({ library(Seurat); library(data.table) }))
msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")
hr  <- function(x) cat("\n=========== ", x, " ===========\n", sep = "")

srt <- readRDS(file.path(CACHE, "sch_scored.rds"))
md  <- srt@meta.data
scores <- fread(file.path(TAB_DIR, "36_cnv_scores.tsv"))
if ("cut" %in% names(scores)) scores[, cut := NULL]
scores <- scores[cell %in% rownames(md)]
k <- match(scores$cell, rownames(md)); stopifnot(!anyNA(k))
scores[, region := md$region[k]]
PHASES <- intersect(c("phase", "phase_filtered", "CellCyclePhase"), colnames(md))
only <- Sys.getenv("PHASE_COL", unset = "")
if (nzchar(only) && only %in% PHASES) PHASES <- only
msg("cycling definitions: ", paste(PHASES, collapse = ", "), " (phase in {S, G2M})")

out <- list()
for (PH in PHASES) {
scores[, cyc := as.integer(as.character(md[[PH]][k]) %in% c("S", "G2M"))]
for (fpr in c(0.01, 0.02, 0.05, 0.10)) {
  cuts <- scores[group == "obs_lymphoid",
                 .(thr = as.numeric(quantile(cnv, 1 - fpr))), by = patient]
  d <- merge(scores[group != "obs_lymphoid" & region %in% REGIONS], cuts, by = "patient")
  d[, mal := cnv > thr]

  ## p_c: cycling among CD45- cells BELOW the cut, per patient x region.
  ## Biased upward (some are true malignant), so the correction under-corrects.
  pc <- d[mal == FALSE, .(p_c = mean(cyc), n_c = .N), by = .(patient, region)]

  agg <- d[mal == TRUE, .(n = .N, p_obs = mean(cyc)), by = .(patient, region)]
  agg <- merge(agg, pc, by = c("patient", "region"), all.x = TRUE)
  ## PPV per patient x region from the same approximation used in step 41
  ppv <- d[, .(scored = .N, called = sum(mal)), by = .(patient, region)]
  ppv[, exp_fp := fpr * pmax(scored - called, 0)]
  ppv[, PPV := pmax(called - exp_fp, 0) / pmax(called, 1)]
  agg <- merge(agg, ppv[, .(patient, region, PPV)], by = c("patient", "region"))

  agg[, p_true := (p_obs - (1 - PPV) * fifelse(is.na(p_c), 0, p_c)) / pmax(PPV, 1e-6)]
  agg[, p_true := pmin(pmax(p_true, 0), 1)]
  agg[, fpr := fpr][, phase := PH]
  out[[paste(PH, fpr)]] <- agg
}
}
res <- rbindlist(out)

hr("observed vs contamination-corrected cycling fraction")
print(res[order(phase, fpr, patient, region),
          .(phase, fpr, patient, region, n, PPV = round(PPV, 3),
            p_obs = round(p_obs, 4), p_contam = round(p_c, 4),
            p_corrected = round(p_true, 4))], row.names = FALSE)
write.table(res, file.path(TAB_DIR, "43_contamination_bounds.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

hr("per-patient delta before and after correction")
w <- dcast(res, phase + fpr + patient ~ region, value.var = c("n", "p_obs", "p_true"))
if (all(c("p_obs_center", "p_obs_periphery") %in% names(w))) {
  w[, delta_obs  := p_obs_periphery  - p_obs_center]
  w[, delta_corr := p_true_periphery - p_true_center]
  w[, usable := n_center >= MIN_CELLS & n_periphery >= MIN_CELLS]
  print(w[order(phase, fpr, patient),
          .(phase, fpr, patient, n_center, n_periphery, usable,
            delta_obs = round(delta_obs, 4), delta_corr = round(delta_corr, 4))],
        row.names = FALSE)
  cat("\nThe correction should move delta UPWARD (periphery contamination is\n",
      "non-cycling normal cells). If delta_obs is already >= 0, correcting\n",
      "cannot rescue a periphery cycling deficit -- the conclusion is robust to\n",
      "the one bias whose sign we know. If delta_obs is negative and delta_corr\n",
      "crosses zero, the apparent deficit WAS the contamination.\n", sep = "")
}
