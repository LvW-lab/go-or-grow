# ============================================================
# 13_darmanis_scores.R
#
# Cycling calls + module scores. Two independent cycling definitions are kept
# on purpose: Seurat/Tirosh CellCycleScoring, and the Ivy GAP PROLIF/G2M sets.
# If they disagree, that is information, not a nuisance to be averaged away.
# ============================================================

R_DIR_BOOT <- Sys.getenv("GOGROW_R", unset = "R")
source(file.path(R_DIR_BOOT, "00_config_sc.R"))
source(file.path(R_DIR_BOOT, "utils_sc.R"))

suppressWarnings(suppressMessages(library(Seurat)))

srt <- readRDS(file.path(CACHE, "darmanis_cnv.rds"))
DefaultAssay(srt) <- "RNA"

## ---- 1. Tirosh cell cycle ----------------------------------
s_g   <- intersect(cc.genes.updated.2019$s.genes,   rownames(srt))
g2m_g <- intersect(cc.genes.updated.2019$g2m.genes, rownames(srt))
msg("cell cycle gene coverage: S ", length(s_g), "/", length(cc.genes.updated.2019$s.genes),
    ", G2M ", length(g2m_g), "/", length(cc.genes.updated.2019$g2m.genes))

srt <- CellCycleScoring(srt, s.features = s_g, g2m.features = g2m_g,
                        set.ident = FALSE)
srt$cc_max  <- pmax(srt$S.Score, srt$G2M.Score)
srt$cycling <- srt$cc_max > CYCLING_CUT

## ---- 2. Ivy GAP module scores ------------------------------
gs <- lapply(GENE_SETS, function(g) intersect(g, rownames(srt)))
hr("gene set coverage in Darmanis")
print(data.frame(set = names(gs),
                 found = lengths(gs),
                 total = lengths(GENE_SETS),
                 row.names = NULL))
if (any(lengths(gs) < 0.6 * lengths(GENE_SETS)))
  message("WARNING: a gene set lost >40% of its members. Scores are not ",
          "comparable to the Ivy GAP values.")

srt <- AddModuleScore(srt, features = gs, name = "MS_", nbin = 24,
                      ctrl = 50, seed = SEED)
## AddModuleScore appends indices; rename back to the set names
idx <- grep("^MS_", colnames(srt@meta.data))
colnames(srt@meta.data)[idx] <- names(gs)

## ---- 3. do the two cycling definitions agree? --------------
hr("Tirosh cycling call vs Ivy GAP PROLIF score")
print(aggregate(PROLIF ~ cycling, data = srt@meta.data, FUN = median))
msg("Spearman(cc_max, PROLIF) = ",
    round(cor(srt$cc_max, srt$PROLIF, method = "spearman"), 3))

hr("cycling fraction by cell type x region (sanity: normal cells should be ~0)")
print(round(prop.table(table(srt$type_pub, srt$region, srt$cycling),
                       c(1, 2))[, , "TRUE"], 3))

## ---- 4. detection depth is the standing confound -----------
## A cycling call is a threshold on a score built from detected genes. If
## periphery cells are shallower, they will look less cycling for free.
hr("depth by region, MALIGNANT cells only")
i <- srt$malignant
print(aggregate(cbind(nCount_RNA, nFeature_RNA) ~ region,
                data = srt@meta.data[i, ], FUN = median))
msg("Spearman(nFeature, cc_max) among malignant = ",
    round(cor(srt$nFeature_RNA[i], srt$cc_max[i], method = "spearman"), 3))

srt$log_nfeat <- log10(srt$nFeature_RNA + 1)
## Spike-in derived RNA content. Unlike log_nfeat this is NOT computed from the
## same expression vector as the module scores, so adjusting for it cannot
## absorb the signal the way a purity proxy did in Ivy GAP.
if (!is.null(srt$ercc_ratio)) {
  srt$log_ercc <- log10(pmax(srt$ercc_ratio, .Machine$double.eps))
  msg("Spearman(log_ercc, cc_max) among malignant = ",
      round(cor(srt$log_ercc[i], srt$cc_max[i], method = "spearman",
                use = "complete.obs"), 3))
}

saveRDS(srt, file.path(CACHE, "darmanis_scored.rds"))
## Select by intersection: 12b names its score cnv_gbm while step 12 names it
## cnv_score, and malignant_pub is absent in releases without cell-type labels.
## Hard-coding the column list means whichever CNV route you take, the run dies
## on the last line after all the work is done.
want <- c("patient", "region", "region_raw", "selection", "type_pub",
          "malignant", "malignant_pub", "cnv_gbm", "cnv_score", "cnv_method",
          "S.Score", "G2M.Score", "cc_max", "cycling",
          "log_nfeat", "log_ercc", "ercc_ratio", names(gs))
have <- intersect(want, colnames(srt@meta.data))
missing <- setdiff(c("patient", "region", "malignant", "cc_max"), have)
if (length(missing))
  stop("essential columns absent from the object: ", paste(missing, collapse = ", "))
msg("saving ", length(have), " columns; not present: ",
    paste(setdiff(want, have), collapse = ", "))
save_table(srt@meta.data[, have], "cell_level_scores")
msg("saved darmanis_scored.rds")
mem_note()
