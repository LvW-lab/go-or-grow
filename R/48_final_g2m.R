# ============================================================
# 48_final_g2m.R -- FINAL analysis: cycling defined as an absolute G2M threshold.
#
# WHY G2M, AND WHY ABSOLUTE
#   The Tirosh phase call is relative -- G1 only when both scores fall below
#   zero -- so the cycling fraction depends on the population scored. An
#   explicit numeric cut on G2M_score is a stated choice instead of an implicit
#   one, and G2M avoids the S-phase problem entirely: the marker validation in
#   step 47 showed our S call tracks PCNA/TYMS correctly but S is where the
#   MCM/PCNA/RRM inflation lives, while G2M markers (MKI67, TOP2A, CDK1, CCNB1)
#   separate 11-18 fold from G1 under our scoring.
#
# REFERENCE SET
#   Scores are recomputed here within the CD45-negative compartment, not the
#   malignant subset. That is a superset of all three malignant definitions, so
#   every candidate cell lands on ONE scale and the `author` definition stops
#   producing NA scores (its cells are not all CNV-malignant). The threshold
#   sweep is reprinted on this scale -- confirm 0.25 still sits where you want
#   it before quoting the result.
#
# THE 609 PROBLEM, HANDLED EXPLICITLY
#   Patient 609 contributes periphery cells and NO core cells. Pooling all
#   patients puts its entire baseline on the periphery side of the comparison.
#   Every estimate below is reported twice: pooled over patients present in
#   BOTH regions (valid), and pooled over everything (shown only so the size of
#   the distortion is visible). If those two disagree, 609 is driving it.
# ============================================================
R_DIR_BOOT <- Sys.getenv("GOGROW_R", unset = "R")
source(file.path(R_DIR_BOOT, "30_config_sch.R"))
suppressWarnings(suppressMessages({
  library(Seurat); library(data.table); library(ggplot2); library(metafor)
}))
theme_set(theme_bw(base_size = 11))
msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")
hr  <- function(x) cat("\n=========== ", x, " ===========\n", sep = "")

G2M_THR <- as.numeric(Sys.getenv("G2M_THR", unset = "0.25"))
REF_SET <- Sys.getenv("G2M_REF", unset = "cd45neg")   # or "malignant"
msg("cycling defined as G2M_score > ", G2M_THR, ", scored within: ", REF_SET)

srt <- readRDS(file.path(CACHE, "sch_scored.rds"))

## ---- rescore on one common scale ------------------------------
MAP <- file.path(dirname(GENE_ORDER), "ensembl_to_symbol.tsv")
map <- fread(MAP)
sym <- map$symbol[match(rownames(srt), map$ensembl)]
keep <- !is.na(sym) & nzchar(sym)
cnt <- GetAssayData(srt, layer = "counts")[keep, ]
rownames(cnt) <- make.unique(sym[keep])
sy <- NormalizeData(CreateSeuratObject(counts = cnt, meta.data = srt@meta.data),
                    verbose = FALSE)

S_FULL <- cc.genes.updated.2019$s.genes
G2M    <- cc.genes.updated.2019$g2m.genes
ref_cells <- if (REF_SET == "malignant") {
  colnames(srt)[srt$malignant %in% TRUE]
} else {
  colnames(srt)[srt$CellAnnotation == "CD45- cells"]
}
msg("reference cells: ", length(ref_cells))
tmp <- CellCycleScoring(subset(sy, cells = ref_cells),
                        s.features = intersect(S_FULL, rownames(sy)),
                        g2m.features = intersect(G2M, rownames(sy)),
                        set.ident = FALSE)
v <- rep(NA_real_, ncol(srt)); names(v) <- colnames(srt)
v[colnames(tmp)] <- tmp$G2M.Score
srt$G2M_final <- unname(v)
v2 <- rep(NA_real_, ncol(srt)); names(v2) <- colnames(srt)
v2[colnames(tmp)] <- tmp$S.Score
srt$S_final <- unname(v2)

md <- srt@meta.data
md <- md[md$region %in% REGIONS, ]
md$region <- factor(md$region, levels = REGIONS)

MALIG <- list()
if ("malignant" %in% names(md))        MALIG$cnv_cd45 <- md$malignant %in% TRUE
if ("malignant_strict" %in% names(md)) MALIG$strict   <- md$malignant_strict %in% TRUE
if ("author_tumour" %in% names(md))    MALIG$author   <- md$author_tumour %in% TRUE
MALIG <- lapply(MALIG, function(x) x & !is.na(md$G2M_final))
msg("cells with a score, by definition: ",
    paste(sprintf("%s=%d", names(MALIG), sapply(MALIG, sum)), collapse = ", "))

hr("threshold sweep on the rescored G2M scale -- confirm the cut")
for (mn in names(MALIG)) {
  m <- MALIG[[mn]]
  cat("\n-- ", mn, " --\n", sep = "")
  for (t in c(0, .05, .10, .15, .20, .25, .30, .40)) {
    f <- tapply(md$G2M_final[m] > t, md$region[m], mean)
    cat(sprintf("  > %.2f : center %.4f  periphery %.4f%s\n", t,
                f[["center"]], f[["periphery"]],
                if (abs(t - G2M_THR) < 1e-9) "   <== chosen" else ""))
  }
}

wilson <- function(k, n) {
  if (n == 0) return(c(NA, NA, NA))
  z <- 1.959964; p <- k / n; d <- 1 + z^2 / n
  c(p, ((p + z^2/(2*n)) - z*sqrt(p*(1-p)/n + z^2/(4*n^2)))/d,
       ((p + z^2/(2*n)) + z*sqrt(p*(1-p)/n + z^2/(4*n^2)))/d)
}

## ---- per patient, then the two poolings -----------------------
res <- list(); pooled <- list()
for (mn in names(MALIG)) {
  d <- md[MALIG[[mn]], ]
  d$cyc <- as.integer(d$G2M_final > G2M_THR)
  per <- rbindlist(lapply(sort(unique(d$patient)), function(p)
    rbindlist(lapply(REGIONS, function(r) {
      g <- d[d$patient == p & d$region == r, ]
      ci <- wilson(sum(g$cyc), nrow(g))
      data.table(malignant_def = mn, patient = p, region = r, n = nrow(g),
                 k = sum(g$cyc), frac = ci[1], lo = ci[2], hi = ci[3],
                 med_genes = median(g$NumberDetectedGenes, na.rm = TRUE))
    }))))
  res[[mn]] <- per

  paired <- intersect(per[region == "center"    & n >= MIN_CELLS, patient],
                      per[region == "periphery" & n >= MIN_CELLS, patient])
  for (scope in c("paired_only", "all_patients")) {
    dd <- if (scope == "paired_only") d[d$patient %in% paired, ] else d
    if (!nrow(dd) || length(unique(dd$region)) < 2) next
    tab <- table(factor(dd$region, levels = REGIONS), dd$cyc)
    ft <- try(fisher.test(tab), silent = TRUE)
    cc <- wilson(sum(dd$cyc[dd$region == "center"]), sum(dd$region == "center"))
    pp <- wilson(sum(dd$cyc[dd$region == "periphery"]), sum(dd$region == "periphery"))
    pooled[[paste(mn, scope)]] <- data.table(
      malignant_def = mn, scope = scope,
      patients = if (scope == "paired_only") length(paired) else length(unique(dd$patient)),
      n_center = sum(dd$region == "center"), n_periph = sum(dd$region == "periphery"),
      p_center = cc[1], c_lo = cc[2], c_hi = cc[3],
      p_periph = pp[1], p_lo = pp[2], p_hi = pp[3],
      OR = if (inherits(ft, "try-error")) NA_real_ else unname(ft$estimate),
      OR_lo = if (inherits(ft, "try-error")) NA_real_ else ft$conf.int[1],
      OR_hi = if (inherits(ft, "try-error")) NA_real_ else ft$conf.int[2],
      p_value = if (inherits(ft, "try-error")) NA_real_ else ft$p.value)
  }
}
per_all <- rbindlist(res); pool_all <- rbindlist(pooled)

hr("PER PATIENT (cycling = G2M > threshold)")
print(per_all[order(malignant_def, patient, region)], row.names = FALSE)
write.table(per_all, file.path(TAB_DIR, "48_per_patient_g2m.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

hr("POOLED -- paired patients only vs all patients")
print(pool_all[, .(malignant_def, scope, patients, n_center, n_periph,
                   p_center = round(p_center, 4), p_periph = round(p_periph, 4),
                   OR = round(OR, 3), OR_lo = round(OR_lo, 3), OR_hi = round(OR_hi, 3),
                   p_value = signif(p_value, 3))], row.names = FALSE)
write.table(pool_all, file.path(TAB_DIR, "48_pooled_g2m.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
cat("\nCompare the two scopes within each malignant definition. If the effect\n",
    "exists only under all_patients, it is patient 609 -- periphery cells with\n",
    "no core counterpart -- and not a regional difference.\n", sep = "")

## ---- FIGURES ---------------------------------------------------
pd <- melt(pool_all, id.vars = c("malignant_def", "scope", "patients",
                                 "n_center", "n_periph", "OR", "OR_lo", "OR_hi", "p_value"),
           measure.vars = list(c("p_center", "p_periph"),
                               c("c_lo", "p_lo"), c("c_hi", "p_hi")),
           value.name = c("frac", "lo", "hi"), variable.name = "region")
pd[, region := factor(ifelse(region == 1, "center", "periphery"), levels = REGIONS)]
pd[, n := ifelse(region == "center", n_center, n_periph)]
lab <- pool_all[, .(malignant_def, scope,
                    txt = sprintf("OR %.2f (%.2f-%.2f)\np = %s | %d patient(s)",
                                  OR, OR_lo, OR_hi, signif(p_value, 2), patients))]

pA <- ggplot(pd, aes(region, frac, fill = region)) +
  geom_col(width = .6) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = .15) +
  geom_text(aes(label = paste0("n=", n)), vjust = -0.5, size = 2.8) +
  geom_text(data = lab, aes(x = 1.5, y = Inf, label = txt), inherit.aes = FALSE,
            vjust = 1.2, size = 2.7) +
  facet_grid(scope ~ malignant_def) +
  expand_limits(y = max(pd$hi, na.rm = TRUE) * 1.6) +
  labs(title = sprintf("Cycling malignant cells (G2M score > %.2f), core vs periphery", G2M_THR),
       subtitle = paste0("Top row: only patients with cells in BOTH regions (valid). Bottom row: all\n",
                         "patients, including 609 which has periphery cells and no core -- shown to\n",
                         "expose the distortion, not as a result. Wilson 95% CIs."),
       y = "fraction in G2M", x = NULL) +
  theme(legend.position = "none")
ggsave(file.path(FIG_DIR, "48_fig1_cycling_g2m.png"), pA, width = 10, height = 7, dpi = 150)

pB <- ggplot(md[Reduce(`|`, MALIG), ], aes(G2M_final, fill = region)) +
  geom_density(alpha = .45) +
  geom_vline(xintercept = G2M_THR, linetype = 2) +
  labs(title = "G2M score distribution, core vs periphery",
       subtitle = sprintf("Dashed line = chosen threshold (%.2f). Scored within the %s compartment.",
                          G2M_THR, REF_SET),
       x = "G2M score")
ggsave(file.path(FIG_DIR, "48_fig2_g2m_density.png"), pB, width = 8, height = 5, dpi = 150)

pC <- ggplot(pool_all[!is.na(OR)],
             aes(OR, interaction(scope, malignant_def, sep = " | "), colour = scope)) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_errorbarh(aes(xmin = OR_lo, xmax = OR_hi), height = .2) +
  geom_point(size = 2.5) + scale_x_log10() +
  labs(title = sprintf("Odds of being in G2M (>%.2f), periphery vs core", G2M_THR),
       subtitle = "Fisher exact intervals. Dashed line = no difference.",
       x = "odds ratio", y = NULL)
ggsave(file.path(FIG_DIR, "48_fig3_forest.png"), pC, width = 9, height = 4.5, dpi = 150)

## ---- classifier-free anchor -----------------------------------
hr("independent anchor: proliferation marker detection, paired patients only")
ens <- map$ensembl[match(c("MKI67", "TOP2A", "CDK1"), map$symbol)]
ens <- ens[!is.na(ens) & ens %in% rownames(srt)]
ex <- GetAssayData(srt, layer = "data")[ens, , drop = FALSE]
rownames(ex) <- c("MKI67", "TOP2A", "CDK1")[seq_len(nrow(ex))]
anchor <- rbindlist(lapply(names(MALIG), function(mn) {
  d <- md[MALIG[[mn]], ]
  per <- res[[mn]]
  paired <- intersect(per[region == "center"    & n >= MIN_CELLS, patient],
                      per[region == "periphery" & n >= MIN_CELLS, patient])
  d <- d[d$patient %in% paired, ]
  if (!nrow(d)) return(NULL)
  cells <- rownames(d)
  rbindlist(lapply(REGIONS, function(r) {
    i <- cells[d$region == r]
    out <- data.table(malignant_def = mn, region = r, n = length(i),
                      med_genes = median(d$NumberDetectedGenes[d$region == r], na.rm = TRUE))
    for (g in rownames(ex)) out[[g]] <- round(mean(ex[g, i] > 0), 4)
    out
  }))
}))
print(anchor, row.names = FALSE)
write.table(anchor, file.path(TAB_DIR, "48_marker_anchor.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
cat("\nThis uses no cell cycle score at all. Read med_genes alongside it: in the\n",
    "strict set the periphery cells are DEEPER than the core cells, so any\n",
    "detection deficit there cannot be a depth artefact and is if anything\n",
    "understated.\n", sep = "")
msg("done -- figures in ", FIG_DIR)
