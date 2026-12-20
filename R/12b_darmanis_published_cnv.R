# ============================================================
# 12b_darmanis_published_cnv.R
#
# Malignant calling from the published per-cell CNV vectors, using the
# canonical GBM lesion: chromosome 7 gain + chromosome 10 loss.
#
# FILE LAYOUT (established from the 09 discovery run)
# ---------------------------------------------------
#   normalized_CNV_vectors_per_cell.csv
#       3590 columns, 3589 named -> first column is a genomic row id and the
#       3589 columns ARE the cells. Rows are genomic positions, in order.
#   normalized_CNV_vectors_per_cell_chromosome_breakpoints.csv
#       two columns (index, breaks) -> the ROW INDICES where one chromosome
#       ends and the next begins. This is the chromosome key: there are no
#       chromosome labels on the rows themselves.
#
# WHY THIS IS NOW THE ONLY MALIGNANT CALL AVAILABLE
# -------------------------------------------------
# Cluster_2d holds cluster NUMBERS (values 8, 12, ... against 12 colours), and
# the GEO_upload xls repeats the same columns. There is no cell-type annotation
# anywhere in this release, so there is no published "Neoplastic" label to use
# as a sensitivity check. The malignant definition rests entirely on this
# script -- state the threshold explicitly in the methods.
#
# WHY chr7/chr10 RATHER THAN OVERALL MAGNITUDE
# --------------------------------------------
# Overall CNV magnitude scores a noisy cell and an aneuploid cell alike. More
# importantly, a chr7/chr10 call has no arithmetic relationship to the
# cell-cycle module: it is a DNA-level property averaged over hundreds of genes
# per chromosome, and cell-cycle genes are a negligible share of that average.
# That independence is what makes P(cycling | malignant) mean something here,
# and it is exactly what the Ivy GAP purity proxy lacked.
#
# +7/-10 is a tumour-level lesion present in most but not all IDH-wildtype GBM.
# A patient without it gets undercalled wholesale, so the per-patient
# distribution is printed -- with 4 patients, losing one is a quarter of the
# design.
# ============================================================

R_DIR_BOOT <- Sys.getenv("GOGROW_R", unset = "R")
source(file.path(R_DIR_BOOT, "00_config_sc.R"))
source(file.path(R_DIR_BOOT, "utils_sc.R"))
suppressWarnings(suppressMessages({ library(Seurat); library(data.table) }))

srt <- readRDS(file.path(CACHE, "darmanis_qc.rds"))

f_cnv <- file.path(DATA_DIR, "CNVs", "normalized_CNV_vectors_per_cell.csv")
f_brk <- file.path(DATA_DIR, "CNVs",
                   "normalized_CNV_vectors_per_cell_chromosome_breakpoints.csv")
if (!file.exists(f_cnv)) stop("missing ", f_cnv)

## ---- 1. CNV matrix: rows = genomic bins, cols = cells -------
hr("CNV matrix")
cnv <- data.table::fread(f_cnv, showProgress = FALSE)
row_id <- as.character(cnv[[1]])
M <- as.matrix(cnv[, -1, with = FALSE])   # bins x cells
rownames(M) <- row_id
rm(cnv); gc()
msg("read ", nrow(M), " genomic rows x ", ncol(M), " cells")
msg("row id examples: ", paste(utils::head(row_id, 4), collapse = ", "))

norm_id <- function(x) gsub("[^A-Za-z0-9]", "", toupper(x))
nx <- function(x) sub("^X", "", norm_id(x))
cells <- colnames(srt)
hit_col <- sum(nx(colnames(M)) %in% nx(cells))
hit_row <- sum(nx(rownames(M)) %in% nx(cells))
msg("cells matched in CNV columns: ", hit_col, " | in CNV rows: ", hit_row)
if (hit_row > hit_col) {
  msg("transposing -- cells were in rows after all")
  M <- t(M)
} else if (hit_col < 0.5 * length(cells)) {
  cat("CNV col ids : ", paste(utils::head(colnames(M), 3), collapse = ", "), "\n")
  cat("Seurat cells: ", paste(utils::head(cells, 3), collapse = ", "), "\n")
  stop("cannot match the CNV table to cells in either orientation.")
}

NEUTRAL <- if (abs(stats::median(M, na.rm = TRUE)) < 0.5) 0 else 1
msg("neutral level inferred as ", NEUTRAL,
    " (overall median ", round(stats::median(M, na.rm = TRUE), 4), ")")

## ---- 2. chromosomes from the breakpoints file ---------------
hr("chromosome assignment from breakpoints")
CHR <- NULL
if (file.exists(f_brk)) {
  brk <- data.table::fread(f_brk, showProgress = FALSE)
  bcol <- if ("breaks" %in% names(brk)) "breaks" else names(brk)[ncol(brk)]
  b <- sort(unique(as.numeric(brk[[bcol]])))
  b <- b[is.finite(b)]
  msg("breakpoints (", length(b), "): ", paste(b, collapse = ", "))

  ## Are these chromosome STARTS or ENDS? If the first value is 1 they are
  ## starts; otherwise treat them as ends.
  if (length(b) >= 20) {
    if (b[1] <= 1) {
      starts <- b
      ends   <- c(b[-1] - 1, nrow(M))
    } else {
      ends   <- b
      starts <- c(1, utils::head(b, -1) + 1)
    }
    if (max(ends) != nrow(M))
      message("WARNING: last breakpoint (", max(ends), ") != number of CNV rows (",
              nrow(M), "). The chromosome mapping may be off by a segment; ",
              "check before trusting chr7/chr10.")
    CHR <- rep(NA_character_, nrow(M))
    labs <- as.character(seq_along(starts))   # in genomic order: 1,2,...,22[,X]
    for (i in seq_along(starts)) {
      s <- max(1, starts[i]); e <- min(nrow(M), ends[i])
      if (s <= e) CHR[s:e] <- labs[i]
    }
    print(table(CHR, useNA = "ifany"))
  } else {
    message("only ", length(b), " breakpoints -- too few to be chromosome bounds")
  }
} else {
  message("no breakpoints file")
}

## ---- 3. score ------------------------------------------------
if (!is.null(CHR) && any(CHR == "7", na.rm = TRUE) && any(CHR == "10", na.rm = TRUE)) {
  s7  <- colMeans(M[which(CHR == "7"),  , drop = FALSE], na.rm = TRUE) - NEUTRAL
  s10 <- colMeans(M[which(CHR == "10"), , drop = FALSE], na.rm = TRUE) - NEUTRAL
  cnv_gbm <- s7 - s10
  METHOD  <- "chr7_gain_minus_chr10_loss"
  msg("chr7 rows: ", sum(CHR == "7", na.rm = TRUE),
      "   chr10 rows: ", sum(CHR == "10", na.rm = TRUE))
  msg("median chr7 deviation ", round(median(s7), 4),
      " | median chr10 deviation ", round(median(s10), 4))
  cat("\nSanity: chr7 should skew POSITIVE and chr10 NEGATIVE in the malignant\n",
      "subpopulation. If both medians are ~0 the mapping is wrong, not the\n",
      "biology -- re-check the breakpoint orientation above.\n", sep = "")
} else {
  message("chromosome mapping unavailable -- falling back to overall magnitude. ",
          "Weaker: a noisy cell and an aneuploid cell score alike.")
  cnv_gbm <- colMeans((M - NEUTRAL)^2, na.rm = TRUE)
  METHOD  <- "overall_magnitude"
}
msg("scoring method: ", METHOD)

k <- match_ids(cells, names(cnv_gbm), label = "cells", min_frac = 0.8)
srt$cnv_gbm    <- as.numeric(cnv_gbm[k])
srt$cnv_method <- METHOD
msg("cells with a CNV score: ", sum(is.finite(srt$cnv_gbm)), " / ", ncol(srt))

## ---- 4. threshold: two-component split, stated not assumed --
v  <- srt$cnv_gbm[is.finite(srt$cnv_gbm)]
km <- stats::kmeans(matrix(v), centers = 2, nstart = 25)
hi <- which.max(km$centers)
cut <- max(v[km$cluster != hi])
sep <- abs(diff(as.numeric(km$centers))) / stats::sd(v)
msg("kmeans split at ", signif(cut, 4),
    "  centres ", paste(signif(sort(km$centers), 4), collapse = " / "),
    "  separation ", round(sep, 2), " SD")
if (sep < 1)
  message("WARNING: the two components are less than 1 SD apart. The ",
          "distribution is probably unimodal and this threshold is being ",
          "forced onto it. Treat the malignant call as unreliable.")
srt$malignant <- is.finite(srt$cnv_gbm) & srt$cnv_gbm > cut
srt$malignant_pub <- NA   # no published cell-type labels exist in this release

hr("CNV score by patient -- watch for a patient lacking +7/-10")
print(do.call(rbind, lapply(sort(unique(srt$patient)), function(p) {
  i <- srt$patient == p & is.finite(srt$cnv_gbm)
  data.frame(patient = p, n = sum(i),
             q25 = round(stats::quantile(srt$cnv_gbm[i], .25), 3),
             med = round(stats::median(srt$cnv_gbm[i]), 3),
             q75 = round(stats::quantile(srt$cnv_gbm[i], .75), 3),
             frac_malignant = round(mean(srt$malignant[i]), 3))
})), row.names = FALSE)
cat("\nA unimodal, low distribution means that patient probably lacks the lesion.\n",
    "Drop them from H1 rather than letting them contribute a diluted estimate.\n", sep = "")

hr("malignant cells by patient x region -- THE NUMBER THAT DECIDES THIS ARM")
print(table(srt$patient[srt$malignant], srt$region[srt$malignant]))

if ("distant" %in% srt$region) {
  hr("malignant fraction in DISTANT tissue -- false-positive check")
  i <- srt$region == "distant"
  msg("distant cells: ", sum(i), "  called malignant: ", sum(srt$malignant[i]),
      " (", round(100 * mean(srt$malignant[i]), 1), "%)")
  cat("\nThis is the cleanest available check on the threshold: distant tissue\n",
      "should carry few or no +7/-10 cells. If it does, raise the cut until it\n",
      "does and rerun -- do not proceed on a caller that fails here.\n", sep = "")
}

hr("malignant fraction by SELECTION x region")
print(round(prop.table(table(srt$selection, srt$region, srt$malignant),
                       c(1, 2))[, , "TRUE"], 3))
cat("\nSelection is a panning marker (e.g. Neurons(Thy1)), not a passive sample.\n",
    "If the panning mix differs between core and periphery, the malignant\n",
    "subset differs by construction and H1 is comparing different experiments.\n",
    sep = "")

save_table(data.frame(cell = colnames(srt), patient = srt$patient,
                      region = srt$region, selection = srt$selection,
                      cnv_gbm = srt$cnv_gbm, malignant = srt$malignant),
           "malignant_calls_published_cnv")
saveRDS(srt, file.path(CACHE, "darmanis_cnv.rds"))
msg("saved darmanis_cnv.rds -- 13/14/15 run unchanged from here")
mem_note()
