# ============================================================
# 15_darmanis_h2.R
#
# H2: within a malignant cell, are migration and proliferation mutually
# exclusive? This is the actual go-or-grow hypothesis, and the first place it
# can be asked in the same cells rather than inferred from bulk regions.
#
# Ivy GAP gave Spearman(INVASION, PROLIF) = -0.449 within CT (n=30 bulk
# samples). That number is exactly what the compositional null produces for
# free, so it was never usable. Here it is testable.
#
# THE NULL: both scores come from one expression vector of fixed total. Swap
# the invasion set for random genes matched on mean-expression bin, rescore,
# recorrelate. The observed value has to beat that distribution, not zero.
# ============================================================

R_DIR_BOOT <- Sys.getenv("GOGROW_R", unset = "R")
source(file.path(R_DIR_BOOT, "00_config_sc.R"))
source(file.path(R_DIR_BOOT, "utils_sc.R"))

suppressWarnings(suppressMessages(library(Seurat)))
srt <- readRDS(file.path(CACHE, "darmanis_scored.rds"))

mal <- subset(srt, subset = malignant)
msg("malignant cells: ", ncol(mal))
DefaultAssay(mal) <- "RNA"
expr <- GetAssayData(mal, layer = "data")
expr <- expr[Matrix::rowSums(expr > 0) >= 10, ]
msg("genes retained for scoring: ", nrow(expr))

## fast module score matched to AddModuleScore's logic: set mean minus
## expression-matched control mean
B <- build_expr_bins(expr, n_bins = 25)
score_set <- function(genes) {
  g <- intersect(genes, rownames(expr))
  if (length(g) == 0) return(rep(NA_real_, ncol(expr)))
  ctrl <- match_random_set(g, B)
  if (!length(ctrl)) return(rep(NA_real_, ncol(expr)))
  as.numeric(Matrix::colMeans(expr[g, , drop = FALSE]) -
             Matrix::colMeans(expr[ctrl, , drop = FALSE]))
}

inv_genes <- intersect(GENE_SETS$INVASION, rownames(expr))
prolif    <- mal$PROLIF
ccmax     <- mal$cc_max

hr("H2 -- observed vs compositional null")
res <- compositional_null_cor(query_genes = inv_genes,
                              fixed_score = prolif,
                              score_fun   = score_set,
                              B = B, n_perm = N_PERM_COMP)
print(data.frame(observed = round(res$observed, 4),
                 null_mean = round(res$null_mean, 4),
                 null_sd   = round(res$null_sd, 4),
                 null_95   = paste0("[", round(res$null_q025, 3), ", ",
                                    round(res$null_q975, 3), "]"),
                 z = round(res$z, 3),
                 p_emp = signif(res$p_emp, 3),
                 row.names = NULL))
cat("\nRead this as: the null mean is the correlation you get from an\n",
    "expression-matched set with no invasion biology. If the observed value\n",
    "sits inside the null 95% band, -0.45-style numbers are an artefact of\n",
    "scoring two modules off one library and carry no evidence for H2.\n", sep = "")
save_table(data.frame(null_cor = res$null_draws), "h2_null_draws")
saveRDS(res, file.path(CACHE, "h2_compositional_null.rds"))

## ---- same test against the threshold-free cycling score ----
hr("H2 vs cc_max (Tirosh, independent gene set from INVASION)")
res2 <- compositional_null_cor(inv_genes, ccmax, score_set, B, N_PERM_COMP)
print(data.frame(observed = round(res2$observed, 4),
                 null_mean = round(res2$null_mean, 4),
                 null_95 = paste0("[", round(res2$null_q025, 3), ", ",
                                  round(res2$null_q975, 3), "]"),
                 z = round(res2$z, 3), p_emp = signif(res2$p_emp, 3),
                 row.names = NULL))

## ---- within-patient, not pooled ----------------------------
## A pooled correlation across 4 patients can be produced entirely by
## between-patient differences. Ivy GAP's -0.449 was never checked for this.
hr("H2 within each patient separately")
wp <- do.call(rbind, lapply(sort(unique(mal$patient)), function(p) {
  i <- mal$patient == p
  if (sum(i) < 30) return(NULL)
  data.frame(patient = p, n = sum(i),
             rho_prolif = round(cor(mal$INVASION[i], mal$PROLIF[i],
                                    method = "spearman"), 3),
             rho_ccmax  = round(cor(mal$INVASION[i], mal$cc_max[i],
                                    method = "spearman"), 3))
}))
print(wp, row.names = FALSE)
save_table(wp, "h2_within_patient")
cat("\nIf the pooled correlation is strong but the within-patient ones are\n",
    "near zero, the signal is between-patient and says nothing about H2.\n", sep = "")

## ---- the discrete version: are cycling cells less invasive? ----
hr("invasion score in cycling vs non-cycling malignant cells")
d <- mal@meta.data
d$cyc <- d$cc_max > CYCLING_CUT
print(aggregate(INVASION ~ cyc + patient, data = d, FUN = median), row.names = FALSE)
m <- glm(cyc ~ INVASION + patient + log_nfeat + region, data = d, family = binomial())
co <- summary(m)$coefficients
print(round(co[c("INVASION", "regionperiphery")[c("INVASION", "regionperiphery") %in%
                                                 rownames(co)], , drop = FALSE], 4))
cat("\nThe INVASION coefficient is H2 with region held constant; the region\n",
    "coefficient is H1 with invasion held constant. Reporting both in one\n",
    "model is the separation the project is built on -- but note INVASION and\n",
    "cc_max are still scored from the same library, so the compositional null\n",
    "above governs the interpretation, not this p-value.\n", sep = "")

## ---- does INVASION just read normal brain? -----------------
hr("INVASION vs non-malignant signal -- is the invasion score a purity proxy?")
msg("Spearman(INVASION, NEURONAL) among malignant = ",
    round(cor(mal$INVASION, mal$NEURONAL, method = "spearman"), 3))
msg("Spearman(INVASION, OLIGO)    among malignant = ",
    round(cor(mal$INVASION, mal$OLIGO, method = "spearman"), 3))
cnvcol <- intersect(c("cnv_gbm", "cnv_score"), colnames(mal@meta.data))
if (length(cnvcol))
  msg("Spearman(INVASION, ", cnvcol[1], ") among malignant = ",
      round(cor(mal$INVASION, mal@meta.data[[cnvcol[1]]], method = "spearman",
                use = "complete.obs"), 3))
cat("\nIf INVASION tracks NEURONAL/OLIGO, it is partly reading ambient or\n",
    "neighbouring normal brain and the whole H2 correlation is dilution again\n",
    "in different clothing.\n", sep = "")
mem_note()
