# ============================================================
# 34_load_qc.R -- load the matrix, attach colData, QC, doublets.
#
# WHAT THE MATRIX ACTUALLY IS (settled by the probe)
#   85.5% of nonzero values are integers; the rest are tiny fractional
#   residuals down to 1e-8, and per-cell totals have CV 0.63. That is not
#   library-size normalisation -- it is ambient-RNA-corrected counts (SoupX /
#   DecontX style), where most entries survive as integers and soup-affected
#   ones acquire a fractional tail. Two consequences:
#     * colSums IS a real depth measure. Use it.
#     * the values are close enough to counts for inferCNV and for Seurat's
#       log-normalisation. The near-zero residuals are noise; they are floored
#       below so they cannot masquerade as detected genes.
#
# colData already carries NumberDetectedGenes, PercentMitochondrial,
# PercentRibosomal and a scran SizeFactor, computed on the ORIGINAL data.
# Those are more trustworthy than anything recomputed from the corrected
# matrix, so QC uses them.
# ============================================================
R_DIR_BOOT <- Sys.getenv("GOGROW_R", unset = "R")
source(file.path(R_DIR_BOOT, "30_config_sch.R"))
suppressWarnings(suppressMessages({ library(data.table); library(Matrix); library(Seurat) }))
hr <- function(x) cat("\n=========== ", x, " ===========\n", sep = "")
msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")

## ---- colData -------------------------------------------------
cd <- fread_gz(F_COLDATA, showProgress = FALSE)
setnames(cd, 1, "cell")
parts <- tstrsplit(as.character(cd$Sample), "_", fixed = TRUE)
cd[, patient := parts[[3]]]
cd[, location := tolower(parts[[4]])]
cd[, region := fifelse(location == "center", "center",
              fifelse(location == "periphery", "periphery", "PBMC"))]
msg("colData: ", nrow(cd), " cells")

hr("patient x region -- ALL cells")
print(table(cd$patient, cd$region))
hr("patient x region -- CD45- (tumour) compartment only")
print(table(cd[CellAnnotation == "CD45- cells"]$patient,
            cd[CellAnnotation == "CD45- cells"]$region))
paired <- names(which(rowSums(table(cd$patient, cd$region)[, c("center", "periphery")] > 0) == 2))
msg("patients with BOTH center and periphery: ", paste(paired, collapse = ", "))
cat("\nAny patient missing a region cannot enter the paired H1 test. With five\n",
    "patients, losing one is a fifth of the design -- state it in the methods\n",
    "rather than letting a pooled analysis quietly absorb it.\n", sep = "")

## ---- matrix --------------------------------------------------
msg("reading the expression matrix (dense text, expect several GB peak)")
d <- fread_gz(F_UMI, showProgress = FALSE)
gid <- as.character(d[[1]]); d[, 1 := NULL]
msg("matrix: ", length(gid), " genes x ", ncol(d), " cells")
m <- as.matrix(d); rm(d); gc()
rownames(m) <- gid
## floor the decontamination residuals: values this small are not evidence a
## gene was detected, and they would inflate nFeature differently per cell
m[m < 0.01] <- 0
m <- Matrix::Matrix(m, sparse = TRUE); gc()
msg("sparse conversion done, density ", round(length(m@x) / prod(dim(m)), 4))

stopifnot(all(colnames(m) %in% cd$cell))
cd <- cd[match(colnames(m), cd$cell)]
meta <- as.data.frame(cd); rownames(meta) <- meta$cell

srt <- CreateSeuratObject(counts = m, meta.data = meta, project = "schmassmann",
                          min.cells = 3, min.features = 0)
rm(m); gc()
srt$corrected_depth <- srt$nCount_RNA

## ---- QC ------------------------------------------------------
## The notebook's fixed cutoffs, PLUS an adaptive per-sample rule. A fixed
## threshold penalises whichever region sequenced shallower, and that alone
## would manufacture a regional cycling difference.
md <- srt@meta.data
drop_fixed <- md$NumberDetectedGenes < QC_MIN_GENES |
              md$PercentMitochondrial > QC_MAX_MITO
mad_out <- function(x, n = QC_MAD_N, side = "both") {
  v <- log10(x + 1); m0 <- median(v, na.rm = TRUE); s <- mad(v, na.rm = TRUE)
  if (!is.finite(s) || s == 0) return(rep(FALSE, length(v)))
  switch(side, lower = v < m0 - n * s, upper = v > m0 + n * s,
         (v < m0 - n * s) | (v > m0 + n * s))
}
drop_adapt <- rep(FALSE, nrow(md))
for (s in unique(md$Sample)) {
  i <- md$Sample == s
  drop_adapt[i] <- mad_out(md$NumberDetectedGenes[i], side = "lower") |
                   mad_out(md$PercentMitochondrial[i], side = "upper")
}
srt$qc_drop <- drop_fixed | drop_adapt

hr("QC drop rate BY REGION -- the number that matters")
tb <- data.frame(region = sort(unique(md$region)))
tb$kept <- sapply(tb$region, function(r) sum(md$region == r & !srt$qc_drop))
tb$dropped <- sapply(tb$region, function(r) sum(md$region == r & srt$qc_drop))
tb$rate <- round(tb$dropped / pmax(tb$kept + tb$dropped, 1), 3)
print(tb, row.names = FALSE)
write.table(tb, file.path(TAB_DIR, "34_qc_by_region.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
if (diff(range(tb$rate[tb$region %in% REGIONS])) > 0.10)
  message("WARNING: QC drops differ by >10 points between center and periphery. ",
          "Report H1 with and without filtering.")

srt <- subset(srt, subset = qc_drop == FALSE)
msg("kept ", ncol(srt), " cells")

## ---- doublets ------------------------------------------------
if (requireNamespace("scDblFinder", quietly = TRUE)) {
  suppressMessages({
    library(scDblFinder); library(SingleCellExperiment)
  })
  sce <- SingleCellExperiment(list(counts = GetAssayData(srt, layer = "counts")))
  sce$sample <- srt$Sample
  set.seed(SEED)
  sce <- scDblFinder(sce, samples = "sample")
  srt$dbl_class <- sce$scDblFinder.class
  srt$dbl_score <- sce$scDblFinder.score
  hr("doublets by region")
  print(table(srt$dbl_class, srt$region))
  cat("\nDoublets matter here beyond the usual reason: a malignant + immune\n",
      "doublet carries a diluted CNV signal and lands near the malignant\n",
      "threshold, so doublet rate differing by region would bias the call.\n", sep = "")
  srt <- subset(srt, subset = dbl_class == "singlet")
  msg("after doublet removal: ", ncol(srt))
} else {
  message("scDblFinder unavailable -- doublets NOT removed. Say so in the methods.")
}

srt <- NormalizeData(srt, verbose = FALSE)
saveRDS(srt, file.path(CACHE, "sch_qc.rds"))
msg("saved sch_qc.rds")
cat("peak RSS: ",
    round(as.numeric(gsub("[^0-9]", "", system("grep VmHWM /proc/self/status",
                                               intern = TRUE))) / 1024 / 1024, 2), " GB\n")
