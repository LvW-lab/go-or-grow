# ============================================================
# 47_cellcycle_diagnostics.R -- is the phase call measuring proliferation?
#
# The phase distributions look wrong: our Tirosh scoring puts ~39% of malignant
# cells in S and ~22% in G2M, against ~19% / ~10% from the authors' call. Before
# blaming the gene lists, test the classifier itself.
#
# The suspicion: sc.tl.score_genes_cell_cycle and Seurat's CellCycleScoring both
# assign G1 only when BOTH scores are negative, and both scores are centred on
# whatever population is being scored. Score a homogeneous malignant compartment
# against itself and the origin lands in the middle of the cloud, so ~half the
# cells fall outside G1 by construction -- regardless of how much proliferation
# there is. scran's cyclone (likely the authors' method) classifies each cell
# against trained marker-pair rankings and does not have this property.
#
# The decisive test is external: do the cells called S or G2M actually express
# proliferation markers more than the cells called G1? A classifier splitting
# noise will show little separation on MKI67, TOP2A and CDK1.
# ============================================================
R_DIR_BOOT <- Sys.getenv("GOGROW_R", unset = "R")
source(file.path(R_DIR_BOOT, "30_config_sch.R"))
suppressWarnings(suppressMessages({
  library(Seurat); library(data.table); library(ggplot2)
}))
theme_set(theme_bw(base_size = 11))
msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")
hr  <- function(x) cat("\n=========== ", x, " ===========\n", sep = "")

srt <- readRDS(file.path(CACHE, "sch_scored.rds"))
md  <- srt@meta.data
## Sections 3 and 4 MUST be run per malignant definition. Reporting them on the
## CNV-only set alone would repeat the mistake the whole arm exists to expose:
## its periphery is ~30% non-tumour cells, which by itself halves proliferation
## marker detection.
MALIG <- list()
if ("malignant" %in% names(md))        MALIG$cnv_cd45 <- md$malignant %in% TRUE
if ("malignant_strict" %in% names(md)) MALIG$strict   <- md$malignant_strict %in% TRUE
if ("author_tumour" %in% names(md))    MALIG$author   <- md$author_tumour %in% TRUE
MALIG <- lapply(MALIG, function(v) v & md$region %in% REGIONS)
msg("malignant cells in center/periphery by definition: ",
    paste(sprintf("%s=%d", names(MALIG), sapply(MALIG, sum)), collapse = ", "))

mal <- MALIG[[1]]   # sections 1-2 (classifier validation) use the broadest set

## ---- 1. where does zero sit in the score cloud? ---------------
hr("1. score distributions -- is the origin inside the cloud?")
sc_tab <- data.frame(
  metric = c("S_score", "G2M_score"),
  min = c(min(md$S_score[mal], na.rm = TRUE),  min(md$G2M_score[mal], na.rm = TRUE)),
  q25 = c(quantile(md$S_score[mal], .25, na.rm = TRUE),
          quantile(md$G2M_score[mal], .25, na.rm = TRUE)),
  median = c(median(md$S_score[mal], na.rm = TRUE), median(md$G2M_score[mal], na.rm = TRUE)),
  q75 = c(quantile(md$S_score[mal], .75, na.rm = TRUE),
          quantile(md$G2M_score[mal], .75, na.rm = TRUE)),
  max = c(max(md$S_score[mal], na.rm = TRUE), max(md$G2M_score[mal], na.rm = TRUE)),
  frac_above_0 = c(mean(md$S_score[mal] > 0, na.rm = TRUE),
                   mean(md$G2M_score[mal] > 0, na.rm = TRUE)))
print(round(sc_tab[, -1], 4), row.names = FALSE)
cat("\nIf the medians sit near 0 and frac_above_0 is near 0.5, the classifier is\n",
    "cutting the population at its own centre. The resulting 'cycling fraction'\n",
    "is then a property of the cut, not of the tumour.\n", sep = "")

p1 <- ggplot(md[mal, ], aes(S_score, G2M_score, colour = phase)) +
  geom_point(size = .5, alpha = .35) +
  geom_hline(yintercept = 0, linetype = 2) + geom_vline(xintercept = 0, linetype = 2) +
  facet_wrap(~region) +
  labs(title = "1. Cell cycle scores, malignant cells",
       subtitle = "Dashed lines are the G1 boundary. If the cloud straddles the origin, the\nphase call is partitioning a continuum rather than finding populations.")
ggsave(file.path(FIG_DIR, "47_score_cloud.png"), p1, width = 9, height = 5, dpi = 150)

## ---- 2. EXTERNAL VALIDATION: do the calls track real markers? --
## This is the test that settles it. Independent of any scoring scheme, cells in
## S or G2M should express proliferation markers more than G1 cells.
hr("2. proliferation marker expression by assigned phase")
MAP <- file.path(dirname(GENE_ORDER), "ensembl_to_symbol.tsv")
map <- fread(MAP)
MARKERS <- c("MKI67", "TOP2A", "CDK1", "CCNB1", "PCNA", "TYMS")
ens <- map$ensembl[match(MARKERS, map$symbol)]
have <- !is.na(ens) & ens %in% rownames(srt)
msg("markers found: ", paste(MARKERS[have], collapse = ", "))

expr <- GetAssayData(srt, layer = "data")[ens[have], , drop = FALSE]
rownames(expr) <- MARKERS[have]
E <- as.data.frame(t(as.matrix(expr[, mal, drop = FALSE])))
E$phase_ours     <- as.character(md$phase[mal])
E$phase_filtered <- as.character(md$phase_filtered[mal])
E$phase_authors  <- as.character(md$CellCyclePhase[mal])

for (cl in c("phase_ours", "phase_filtered", "phase_authors")) {
  cat("\n--", cl, "-- mean log-normalised expression\n")
  agg <- aggregate(E[, MARKERS[have]], by = list(phase = E[[cl]]), FUN = mean)
  print(round(agg[, -1], 3), row.names = FALSE)
  cat("  (phases: ", paste(agg$phase, collapse = ", "), ")\n", sep = "")
  ## separation ratio: markers in the non-G1 groups vs G1
  g1 <- agg[agg$phase == "G1", MARKERS[have], drop = FALSE]
  ng <- colMeans(agg[agg$phase != "G1", MARKERS[have], drop = FALSE])
  if (nrow(g1))
    cat("  non-G1 / G1 ratio: ",
        paste(sprintf("%s %.2f", MARKERS[have], as.numeric(ng) / pmax(as.numeric(g1), 1e-6)),
              collapse = "  "), "\n", sep = "")
}
cat("\nA classifier that is finding real cycling cells should show MKI67, TOP2A\n",
    "and CDK1 several-fold higher outside G1. Ratios near 1 mean the split is\n",
    "not tracking proliferation, whatever the phase proportions look like.\n", sep = "")

## ---- 3. model-free proliferation comparison -------------------
## No scoring scheme at all: what fraction of malignant cells detect MKI67 or
## TOP2A? Crude and detection-limited, but it involves no classifier and no
## reference population, so it cannot inherit either problem.
hr("3. marker detection rate by region -- no classifier, every malignant definition")
det_all <- rbindlist(lapply(names(MALIG), function(mn) {
  m <- MALIG[[mn]]
  gs <- intersect(c("MKI67", "TOP2A", "CDK1", "CCNB1"), rownames(expr))
  rbindlist(lapply(REGIONS, function(r) {
    i <- m & md$region == r
    d <- data.frame(malignant_def = mn, region = r, n = sum(i),
                    med_genes = median(md$NumberDetectedGenes[i], na.rm = TRUE))
    for (g in gs) d[[g]] <- round(mean(expr[g, i] > 0), 4)
    d
  }))
}))
print(det_all, row.names = FALSE)
write.table(det_all, file.path(TAB_DIR, "47_marker_detection.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
cat("\nThis is the cleanest comparison available: no cell cycle classifier, no\n",
    "scoring reference, just whether a proliferation transcript was detected.\n",
    "Check med_genes first -- if depth matches between regions, a detection gap\n",
    "is not a depth artefact.\n\n",
    "Then compare ACROSS malignant definitions. A gap that is large under\n",
    "cnv_cd45 and small under strict was the non-tumour cells; a gap that\n",
    "persists under strict is the first classifier-free evidence in this whole\n",
    "project that periphery tumour cells really do proliferate less.\n", sep = "")

## ratio per definition, so the comparison is one number
hr("3b. periphery / center detection ratio by malignant definition")
rat <- dcast(det_all, malignant_def ~ region,
             value.var = intersect(c("MKI67", "TOP2A", "CDK1"), names(det_all)))
print(rat, row.names = FALSE)
for (mn in names(MALIG)) {
  a <- det_all[malignant_def == mn & region == "center"]
  b <- det_all[malignant_def == mn & region == "periphery"]
  gs <- intersect(c("MKI67", "TOP2A", "CDK1"), names(det_all))
  cat(sprintf("  %-9s  %s   (n %d vs %d)\n", mn,
              paste(sprintf("%s %.2f", gs,
                            as.numeric(b[, ..gs]) / pmax(as.numeric(a[, ..gs]), 1e-9)),
                    collapse = "  "), a$n, b$n))
}

## ---- 4. what an absolute threshold would give -----------------
hr("4. cycling fraction under an absolute G2M threshold")
cat("The relative rule (G1 iff both scores < 0) is the problem. An explicit\n",
    "threshold on G2M_score is at least a stated choice, and G2M avoids the\n",
    "S-phase inflation entirely.\n\n", sep = "")
for (mn in names(MALIG)) {
  m <- MALIG[[mn]]
  cat("\n-- ", mn, " (n = ", sum(m), ") --\n", sep = "")
  for (thr in c(0, 0.05, 0.10, 0.15, 0.25)) {
    f <- tapply(md$G2M_score[m] > thr, md$region[m], mean)
    n <- table(md$region[m])
    cat(sprintf("  G2M_score > %.2f :  center %.4f (n %d)   periphery %.4f (n %d)\n",
                thr, f[["center"]], n[["center"]], f[["periphery"]], n[["periphery"]]))
  }
}
cat("\nCompare the same threshold across definitions before reading a regional\n",
    "difference. Under cnv_cd45 roughly a third of the periphery cells are not\n",
    "tumour cells and cannot be in G2M, so a gap there is expected whether or\n",
    "not the biology is real.\n", sep = "")
cat("\nPick the threshold from the score distribution (figure 47_score_cloud),\n",
    "not from which one separates the regions.\n", sep = "")

p4dat <- rbindlist(lapply(names(MALIG), function(mn)
  data.frame(md[MALIG[[mn]], c("G2M_score", "region")], malignant_def = mn)))
p4 <- ggplot(p4dat, aes(G2M_score, fill = region)) +
  facet_wrap(~malignant_def, ncol = 1, scales = "free_y") +
  geom_density(alpha = .45) +
  geom_vline(xintercept = c(0, .1, .25), linetype = c(2, 3, 4)) +
  labs(title = "4. G2M score distribution by region and malignant definition",
       subtitle = "Lines mark candidate absolute thresholds. A shoulder or second mode would\njustify one; a smooth unimodal curve means any cut is arbitrary.")
ggsave(file.path(FIG_DIR, "47_g2m_threshold.png"), p4, width = 8, height = 5, dpi = 150)
msg("figures written")
