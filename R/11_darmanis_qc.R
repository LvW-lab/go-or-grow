# ============================================================
# 11_darmanis_qc.R
#
# Adaptive per-plate QC. The thing to watch is not how many cells are dropped
# but WHERE they are dropped from: if QC removes periphery cells preferentially,
# it manufactures a regional difference out of nothing.
# ============================================================

R_DIR_BOOT <- Sys.getenv("GOGROW_R", unset = "R")
source(file.path(R_DIR_BOOT, "00_config_sc.R"))
source(file.path(R_DIR_BOOT, "utils_sc.R"))

suppressWarnings(suppressMessages(library(Seurat)))

srt <- readRDS(file.path(CACHE, "darmanis_raw.rds"))
msg("loaded ", ncol(srt), " cells")

md <- srt@meta.data
grp <- if (all(is.na(md$plate))) md$patient else md$plate
md$.grp <- as.character(grp)

drop <- rep(FALSE, nrow(md))
for (g in unique(md$.grp)) {
  i <- md$.grp == g
  drop[i] <- mad_outlier(md$nFeature_RNA[i], side = "lower") |
             mad_outlier(md$nCount_RNA[i],   side = "lower") |
             mad_outlier(md$percent_mt[i],   side = "upper")
}
drop <- drop | md$nFeature_RNA < QC_MIN_GENES | md$percent_mt > QC_MAX_MITO_ABS
if (all(md$percent_mt == 0, na.rm = TRUE))
  message("NOTE: percent_mt is uniformly 0 -- no mitochondrial genes in this ",
          "matrix. QC rests on depth and gene detection alone; the mito rule ",
          "contributed nothing and should not be claimed in the methods.")

hr("QC drop rate BY REGION -- the number that matters")
## Build explicitly: table() returns ONE column when nothing is dropped, and
## the old indexing then produced a missing `dropped` column and an error.
regs <- sort(unique(md$region))
tab <- data.frame(
  region  = regs,
  kept    = vapply(regs, function(r) sum(md$region == r & !drop), numeric(1)),
  dropped = vapply(regs, function(r) sum(md$region == r &  drop), numeric(1)),
  row.names = NULL)
tab$drop_rate <- round(tab$dropped / pmax(tab$kept + tab$dropped, 1), 3)
print(tab, row.names = FALSE)
save_table(tab, "qc_drop_by_region")

if (length(regs) == 2 && abs(diff(tab$drop_rate)) > 0.10)
  message("WARNING: QC drop rates differ by >10 points between regions. ",
          "Report the analysis both with and without QC filtering.")

hr("QC drop rate by patient x region")
print(round(prop.table(table(md$patient, md$region, drop), c(1, 2))[, , "TRUE"], 3))

srt$qc_pass <- !drop
srt <- subset(srt, subset = qc_pass)
msg("kept ", ncol(srt), " cells")

## Normalise on the log-normalised RNA assay, not SCT. SCT's reduced gene
## universe breaks AddModuleScore binning, and the module scores here have to
## stay comparable to the Ivy GAP ones anyway.
srt <- NormalizeData(srt, verbose = FALSE)
srt <- FindVariableFeatures(srt, nfeatures = 2000, verbose = FALSE)

saveRDS(srt, file.path(CACHE, "darmanis_qc.rds"))
msg("saved darmanis_qc.rds")
mem_note()
