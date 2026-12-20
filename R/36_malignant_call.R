# ============================================================
# 36_malignant_call.R -- call malignant cells with a threshold that is derived,
# not chosen.
#
# The notebook picked leiden clusters on a CNV embedding by eye. Clustering
# finds groups; it does not say which group is malignant, and that gap is where
# the arbitrariness entered. Here:
#
#   score  = mean(chr7) - mean(chr10), the canonical GBM lesion. Averaged over
#            hundreds of genes per chromosome, so cell-cycle genes contribute
#            negligibly -- "is it malignant" and "is it cycling" stay nearly
#            independent measurements, which is exactly what the Ivy GAP purity
#            proxy could not offer.
#   cut    = a stated upper quantile of the TISSUE LYMPHOCYTE scores from the
#            same inferCNV run. Those cells are certainly not malignant, so
#            this is an empirical false-positive rate, chosen in advance rather
#            than read off the shape of the tumour distribution.
#
# Cost: +7/-10 is present in most but not all IDH-wildtype GBM. A patient
# lacking it is undercalled wholesale, so per-patient distributions are printed.
# ============================================================
R_DIR_BOOT <- Sys.getenv("GOGROW_R", unset = "R")
source(file.path(R_DIR_BOOT, "30_config_sch.R"))
suppressWarnings(suppressMessages({ library(Seurat); library(infercnv) }))
msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")
hr <- function(x) cat("\n=========== ", x, " ===========\n", sep = "")

FPR <- as.numeric(Sys.getenv("CNV_FPR", unset = "0.01"))   # target false-positive rate
srt <- readRDS(file.path(CACHE, "sch_qc.rds"))
srt$cnv_gbm <- NA_real_; srt$cnv_group <- NA_character_

all_rows <- list()
for (p in sort(unique(srt$patient))) {
  f <- file.path(RES_DIR, "infercnv", p, "run.final.infercnv_obj")
  if (!file.exists(f)) { message("no inferCNV output for patient ", p, " -- skipped"); next }
  obj <- readRDS(f)
  E <- obj@expr.data
  go <- obj@gene_order
  chr <- as.character(go$chr)
  chr <- sub("^chr", "", chr)
  i7  <- which(chr == "7"); i10 <- which(chr == "10")
  if (!length(i7) || !length(i10)) { message("patient ", p, ": chr7/chr10 rows absent"); next }
  s7  <- colMeans(E[i7, , drop = FALSE])
  s10 <- colMeans(E[i10, , drop = FALSE])
  sc  <- s7 - s10

  grp <- rep(NA_character_, length(sc)); names(grp) <- names(sc)
  for (g in names(obj@observation_grouped_cell_indices))
    grp[obj@observation_grouped_cell_indices[[g]]] <- g
  for (g in names(obj@reference_grouped_cell_indices))
    grp[obj@reference_grouped_cell_indices[[g]]] <- g
  if (all(is.na(grp))) stop("patient ", p, ": could not recover cell groups from ",
                            "the inferCNV object")

  neg <- sc[grp == "obs_lymphoid"]
  cut <- if (length(neg) >= 50) as.numeric(quantile(neg, 1 - FPR)) else NA_real_
  msg("patient ", p, ": ", length(sc), " cells, ", length(neg),
      " lymphocyte controls, cut = ", signif(cut, 4),
      " (", 100 * FPR, "% FPR)")
  ## Medians over ALL cells are dominated by the reference and lymphocyte cells,
  ## and denoise=TRUE snaps those to exactly 1 -- so an all-cell median sits at
  ## ~0 for both chromosomes no matter how strong the tumour signal is, and
  ## chr7 and chr10 can even print identical values. Split by group instead.
  cd45 <- grepl("^obs_CD45neg", grp)
  lym  <- grp == "obs_lymphoid"
  msg("   chr7 dev  CD45-: ", round(median(s7[cd45]) - 1, 4),
      "  lymphoid: ", round(median(s7[lym]) - 1, 4))
  msg("   chr10 dev CD45-: ", round(median(s10[cd45]) - 1, 4),
      "  lymphoid: ", round(median(s10[lym]) - 1, 4))
  msg("   score     CD45-: ", round(median(sc[cd45]), 4),
      "  lymphoid: ", round(median(sc[lym]), 4),
      "  |  CD45- above cut: ", round(mean(sc[cd45] > cut), 3))

  msg("   chr7 rows ", length(i7), ", chr10 rows ", length(i10),
      " of ", nrow(E), " gene rows")
  cells <- intersect(names(sc), colnames(srt))
  srt$cnv_gbm[match(cells, colnames(srt))] <- sc[cells]
  srt$cnv_group[match(cells, colnames(srt))] <- grp[cells]
  all_rows[[p]] <- data.frame(patient = p, cell = cells, cnv = sc[cells],
                              group = grp[cells], cut = cut)
}

if (!length(all_rows))
  stop("no inferCNV outputs were readable -- check results/schmassmann/infercnv/*/")
msg("patients with usable CNV output: ", paste(names(all_rows), collapse = ", "))
missing <- setdiff(sort(unique(srt$patient)), names(all_rows))
if (length(missing))
  message("NO CNV OUTPUT for: ", paste(missing, collapse = ", "),
          " -- those patients drop out of every downstream analysis. If one of ",
          "them is a paired patient, that is a third of the H1 design.")

df <- do.call(rbind, all_rows)
cuts <- tapply(df$cut, df$patient, function(x) x[1])

## Two flags, and the distinction matters.
##
## malignant_any -- anything above the cut, INCLUDING the lymphocyte controls
##   and the myeloid reference cells. Only for measuring the false-positive
##   rate; never for analysis.
##
## malignant -- above the cut AND in the CD45- compartment. The lymphocytes are
##   calibration cells: they exist to set the threshold, not to be candidates.
##   Nobody would call a CD8 T cell malignant on CNV grounds when CD45 already
##   says it is a T cell, and letting them through inflates the periphery
##   contamination enormously -- 5% of ~2900 periphery lymphocytes is ~146
##   cells against only ~200 real tumour cells there, while in the core the
##   same 5% is swamped by ~2700. Same threshold, tenfold difference in
##   contamination, purely from what else is in the compartment.
srt$malignant_any <- FALSE
for (p in names(cuts)) {
  i <- srt$patient == p & !is.na(srt$cnv_gbm)
  srt$malignant_any[i] <- srt$cnv_gbm[i] > cuts[[p]]
}
in_cd45 <- srt$CellAnnotation == "CD45- cells"
srt$malignant <- srt$malignant_any & in_cd45

hr("effect of restricting the call to the CD45- compartment")
print(data.frame(
  region = REGIONS,
  called_any = sapply(REGIONS, function(r) sum(srt$malignant_any & srt$region == r)),
  called_cd45 = sapply(REGIONS, function(r) sum(srt$malignant & srt$region == r)),
  dropped_controls = sapply(REGIONS, function(r)
    sum(srt$malignant_any & !in_cd45 & srt$region == r)),
  row.names = NULL))
cat("\nThe dropped cells are lymphocytes and reference myeloid cells that were\n",
    "never analysis candidates. Their count is the false-positive rate doing\n",
    "its job -- it is what the calibration cells are FOR.\n", sep = "")

hr("observed FPR among the lymphocyte controls (should match the target)")
lym <- srt$cnv_group == "obs_lymphoid" & !is.na(srt$cnv_group)
print(data.frame(
  region = REGIONS,
  lymphocytes = sapply(REGIONS, function(r) sum(lym & srt$region == r)),
  above_cut = sapply(REGIONS, function(r) sum(lym & srt$malignant_any & srt$region == r)),
  rate = sapply(REGIONS, function(r)
    round(mean(srt$malignant_any[lym & srt$region == r]), 4)),
  row.names = NULL))
cat("\nIf this sits near the target FPR in BOTH regions, the caller is doing\n",
    "exactly what it was told and the periphery problem is prevalence, not\n",
    "calibration -- a distinction worth making explicitly in the methods.\n", sep = "")

hr("chr7-chr10 score by patient x cell group -- the separation that justifies the cut")
summ <- do.call(rbind, lapply(split(df, list(df$patient, df$group), drop = TRUE), function(x)
  data.frame(patient = x$patient[1], group = x$group[1], n = nrow(x),
             q25 = round(quantile(x$cnv, .25), 4),
             med = round(median(x$cnv), 4),
             q75 = round(quantile(x$cnv, .75), 4),
             q99 = round(quantile(x$cnv, .99), 4),
             cut = round(x$cut[1], 4),
             frac_above = round(mean(x$cnv > x$cut[1]), 3))))
print(summ[order(summ$patient, summ$group), ], row.names = FALSE)
write.table(summ, file.path(TAB_DIR, "36_cnv_by_group.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
cat("\nRead frac_above per group. obs_lymphoid should sit at roughly the target\n",
    "FPR by construction -- that is not evidence, it is the definition. The\n",
    "evidence is obs_CD45neg_* sitting far ABOVE it. If the CD45- fraction is\n",
    "close to the lymphocyte fraction, +7/-10 is not separating cells in this\n",
    "cohort and the malignant call fails for that patient.\n", sep = "")

hr("FALSE POSITIVES among tissue lymphocytes (should be ~the target FPR)")
lym <- srt$cnv_group == "obs_lymphoid" & !is.na(srt$cnv_group)
print(table(patient = srt$patient[lym], called_malignant = srt$malignant[lym]))

hr("malignant cells per patient per region -- THE NUMBER THAT DECIDES THIS ARM")
print(table(srt$patient[srt$malignant], srt$region[srt$malignant]))

hr("malignant fraction WITHIN the CD45- compartment")
cd45 <- srt$CellAnnotation == "CD45- cells" & srt$region %in% REGIONS
print(round(prop.table(table(srt$region[cd45], srt$malignant[cd45]), 1), 3))
cat("\nThe CD45- compartment also holds endothelium, astrocytes and\n",
    "oligodendrocytes, so a fraction well below 1 is expected -- especially at\n",
    "the periphery, which is the whole reason a per-cell malignant call is\n",
    "needed rather than a regional comparison of bulk tumour tissue.\n", sep = "")

if ("CellAnnotationFine" %in% colnames(srt@meta.data)) {
  hr("our CNV call vs the authors' fine annotation (cross-check, not ground truth)")
  print(table(srt$CellAnnotationFine[cd45], srt$malignant[cd45]))
}

write.table(df, file.path(TAB_DIR, "36_cnv_scores.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
saveRDS(srt, file.path(CACHE, "sch_malignant.rds"))
msg("saved sch_malignant.rds")
