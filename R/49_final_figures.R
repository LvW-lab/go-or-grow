# ============================================================
# 49_final_figures.R -- final figures, pooled across patients.
#
# THE RESULT
#   With a clean malignant call and only patients present in both regions,
#   the fraction of malignant cells in G2M is 0.2021 in the core and 0.2021 at
#   the periphery. OR 1.000, p = 1.00. No regional difference.
#
#   Two ordinary methodological shortcuts each turn that null into a
#   significant deficit, and together they compound:
#     CNV-only malignant call (periphery ~30% non-tumour)  OR 0.599  p 0.030
#     pooling a patient with no core sample (609)          OR 0.585  p 0.019
#     both                                                 OR 0.427  p 2e-05
#
#   That is the finding. Not "no effect" -- a demonstration of how a specific,
#   widely-used pair of choices generates an effect that is not there, in data
#   where both can be removed and the effect disappears.
#
# Self-contained: rescores from sch_scored.rds so the figures do not depend on
# step 48 having run.
# ============================================================
R_DIR_BOOT <- Sys.getenv("GOGROW_R", unset = "R")
source(file.path(R_DIR_BOOT, "30_config_sch.R"))
suppressWarnings(suppressMessages({
  library(Seurat); library(data.table); library(ggplot2)
}))
theme_set(theme_bw(base_size = 12) +
          theme(panel.grid.minor = element_blank(),
                strip.background = element_rect(fill = "grey92")))
msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")
hr  <- function(x) cat("\n=========== ", x, " ===========\n", sep = "")

G2M_THR <- as.numeric(Sys.getenv("G2M_THR", unset = "0.25"))
PAL <- c(center = "#3C6E9F", periphery = "#C4552B")

## ---- rescore within the CD45- compartment ---------------------
srt <- readRDS(file.path(CACHE, "sch_scored.rds"))
map <- fread(file.path(dirname(GENE_ORDER), "ensembl_to_symbol.tsv"))
sym <- map$symbol[match(rownames(srt), map$ensembl)]
keep <- !is.na(sym) & nzchar(sym)
cnt <- GetAssayData(srt, layer = "counts")[keep, ]
rownames(cnt) <- make.unique(sym[keep])
sy <- NormalizeData(CreateSeuratObject(counts = cnt, meta.data = srt@meta.data),
                    verbose = FALSE)
ref_cells <- colnames(srt)[srt$CellAnnotation == "CD45- cells"]
tmp <- CellCycleScoring(subset(sy, cells = ref_cells),
                        s.features = intersect(cc.genes.updated.2019$s.genes, rownames(sy)),
                        g2m.features = intersect(cc.genes.updated.2019$g2m.genes, rownames(sy)),
                        set.ident = FALSE)
v <- rep(NA_real_, ncol(srt)); names(v) <- colnames(srt)
v[colnames(tmp)] <- tmp$G2M.Score
srt$G2M_final <- unname(v)
v2 <- rep(NA_real_, ncol(srt)); names(v2) <- colnames(srt)
v2[colnames(tmp)] <- tmp$S.Score
srt$S_final <- unname(v2)

md <- srt@meta.data
md <- md[md$region %in% REGIONS & !is.na(md$G2M_final), ]
md$region <- factor(md$region, levels = REGIONS)
## Three phase calls, so the distribution figures can show whether the
## conclusion depends on how "phase" is defined:
##   abs      absolute thresholds on both scores, G2M taking precedence. This is
##            the definition the headline analysis uses, extended to three levels.
##   relative the Seurat/Tirosh convention: G1 only when both scores are below
##            zero, otherwise argmax. Population-dependent, shown for comparison.
##   authors  CellCyclePhase as shipped. Fails the marker validation in step 47
##            (its S class does not track PCNA/TYMS), so it is a comparator.
S_THR <- as.numeric(Sys.getenv("S_THR", unset = as.character(G2M_THR)))
md$phase_abs <- ifelse(md$G2M_final > G2M_THR, "G2M",
                ifelse(md$S_final   > S_THR,   "S", "G1"))
md$phase_relative <- ifelse(md$S_final < 0 & md$G2M_final < 0, "G1",
                     ifelse(md$G2M_final > md$S_final, "G2M", "S"))
md$phase_authors <- as.character(md$CellCyclePhase)
PHASE_DEFS <- c("phase_abs", "phase_relative", "phase_authors")
msg("phase thresholds: G2M > ", G2M_THR, ", S > ", S_THR)

MALIG <- list(cnv_cd45 = md$malignant %in% TRUE,
              strict   = md$malignant_strict %in% TRUE,
              author   = md$author_tumour %in% TRUE)

wilson <- function(k, n) {
  if (n == 0) return(c(NA, NA, NA))
  z <- 1.959964; p <- k / n; d <- 1 + z^2 / n
  c(p, ((p + z^2/(2*n)) - z*sqrt(p*(1-p)/n + z^2/(4*n^2)))/d,
       ((p + z^2/(2*n)) + z*sqrt(p*(1-p)/n + z^2/(4*n^2)))/d)
}
paired_patients <- function(d) {
  tb <- as.data.table(d)[, .(n = .N), by = .(patient, region)]
  intersect(tb[region == "center" & n >= MIN_CELLS, patient],
            tb[region == "periphery" & n >= MIN_CELLS, patient])
}

## ---- pooled estimates -----------------------------------------
pool <- rbindlist(lapply(names(MALIG), function(mn) {
  d <- md[MALIG[[mn]], ]
  d$cyc <- as.integer(d$G2M_final > G2M_THR)
  ok <- paired_patients(d)
  rbindlist(lapply(c("paired_only", "all_patients"), function(scope) {
    dd <- if (scope == "paired_only") d[d$patient %in% ok, ] else d
    if (!nrow(dd) || length(unique(dd$region)) < 2) return(NULL)
    tab <- table(factor(dd$region, levels = REGIONS), factor(dd$cyc, levels = c(0, 1)))
    ft <- fisher.test(tab)
    cc <- wilson(tab["center", "1"], sum(tab["center", ]))
    pp <- wilson(tab["periphery", "1"], sum(tab["periphery", ]))
    data.table(malignant_def = mn, scope = scope,
               patients = length(unique(dd$patient)),
               n_center = sum(tab["center", ]), n_periph = sum(tab["periphery", ]),
               p_center = cc[1], c_lo = cc[2], c_hi = cc[3],
               p_periph = pp[1], p_lo = pp[2], p_hi = pp[3],
               OR = unname(ft$estimate), OR_lo = ft$conf.int[1],
               OR_hi = ft$conf.int[2], p_value = ft$p.value)
  }))
}))

## Label each row by which methodological shortcuts it involves. This is the
## organising idea of the whole figure set.
pool[, shortcut := fifelse(
  malignant_def == "strict"   & scope == "paired_only",  "neither (valid)",
  fifelse(malignant_def == "author" & scope == "paired_only", "neither (author call)",
  fifelse(scope == "paired_only", "contaminated malignant call",
  fifelse(malignant_def == "strict" | malignant_def == "author",
          "unpaired patient pooled", "both shortcuts"))))]
pool[, lab := sprintf("%s | %s", malignant_def, scope)]
hr("POOLED ESTIMATES")
print(pool[, .(malignant_def, scope, shortcut, patients, n_center, n_periph,
               p_center = round(p_center, 4), p_periph = round(p_periph, 4),
               OR = round(OR, 3), lo = round(OR_lo, 3), hi = round(OR_hi, 3),
               p = signif(p_value, 3))], row.names = FALSE)
write.table(pool, file.path(TAB_DIR, "49_pooled.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

PDF <- file.path(FIG_DIR, "49_final_figures.pdf")
pdf(PDF, width = 9, height = 6, onefile = TRUE)
put <- function(p, name, w = 9, h = 6) {
  print(p); ggsave(file.path(FIG_DIR, paste0(name, ".png")), p,
                   width = w, height = h, dpi = 200)
}

## ---- FIGURE 1: the headline null ------------------------------
prim <- pool[malignant_def == "strict" & scope == "paired_only"]
pd <- data.table(region = factor(REGIONS, levels = REGIONS),
                 frac = c(prim$p_center, prim$p_periph),
                 lo = c(prim$c_lo, prim$p_lo), hi = c(prim$c_hi, prim$p_hi),
                 n = c(prim$n_center, prim$n_periph))
f1 <- ggplot(pd, aes(region, frac, fill = region)) +
  geom_col(width = .55) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = .12, linewidth = .6) +
  geom_text(aes(label = sprintf("%.1f%%\n(n=%d)", 100 * frac, n)),
            vjust = -0.4, size = 3.6) +
  scale_fill_manual(values = PAL) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  expand_limits(y = max(pd$hi) * 1.45) +
  annotate("text", x = 1.5, y = max(pd$hi) * 1.35,
           label = sprintf("OR %.2f (95%% CI %.2f-%.2f), p = %.2f",
                           prim$OR, prim$OR_lo, prim$OR_hi, prim$p_value),
           size = 3.8) +
  labs(title = sprintf("Cycling malignant cells (G2M score > %.2f)", G2M_THR),
       subtitle = paste0("Two-evidence malignant call, patients with cells in both regions.\n",
                         "Wilson 95% intervals. ", prim$patients, " patient."),
       y = "malignant cells in G2M", x = NULL) +
  theme(legend.position = "none")
put(f1, "49_fig1_headline_null", 6, 6)

## ---- FIGURE 2: how each shortcut moves the answer -------------
ord <- pool[order(-OR)]
ord[, lab := factor(lab, levels = lab)]
f2 <- ggplot(ord, aes(OR, lab, colour = shortcut)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey40") +
  geom_errorbarh(aes(xmin = OR_lo, xmax = OR_hi), height = .22, linewidth = .6) +
  geom_point(size = 3) +
  geom_text(aes(label = sprintf("p = %s", signif(p_value, 2))),
            hjust = -0.25, vjust = -0.9, size = 3, show.legend = FALSE) +
  scale_x_log10(breaks = c(0.25, 0.5, 1, 2)) +
  labs(title = "The same cells, six analysis choices",
       subtitle = paste0("Odds of a malignant cell being in G2M, periphery vs core.\n",
                         "The valid analysis sits at OR = 1. Each shortcut pulls it away from 1."),
       x = "odds ratio (periphery vs core)", y = NULL, colour = NULL) +
  theme(legend.position = "bottom")
put(f2, "49_fig2_shortcut_forest", 10, 5.5)

## ---- FIGURE 3: all six, as fractions --------------------------
pd3 <- melt(pool, id.vars = c("malignant_def", "scope", "shortcut", "patients",
                              "n_center", "n_periph", "OR", "p_value"),
            measure.vars = list(c("p_center", "p_periph"),
                                c("c_lo", "p_lo"), c("c_hi", "p_hi")),
            value.name = c("frac", "lo", "hi"), variable.name = "reg")
pd3[, region := factor(ifelse(reg == 1, "center", "periphery"), levels = REGIONS)]
pd3[, n := ifelse(region == "center", n_center, n_periph)]
lab3 <- pool[, .(malignant_def, scope,
                 txt = sprintf("OR %.2f, p = %s", OR, signif(p_value, 2)))]
f3 <- ggplot(pd3, aes(region, frac, fill = region)) +
  geom_col(width = .6) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = .12) +
  geom_text(aes(label = paste0("n=", n)), vjust = -0.4, size = 2.7) +
  geom_text(data = lab3, aes(x = 1.5, y = Inf, label = txt), inherit.aes = FALSE,
            vjust = 1.4, size = 3) +
  scale_fill_manual(values = PAL) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  facet_grid(scope ~ malignant_def) +
  expand_limits(y = max(pd3$hi, na.rm = TRUE) * 1.5) +
  labs(title = "Cycling fraction under every combination",
       subtitle = paste0("Columns: malignant call. Rows: which patients are pooled.\n",
                         "Only the top-left panel (strict, paired) is a valid comparison."),
       y = "malignant cells in G2M", x = NULL) +
  theme(legend.position = "none")
put(f3, "49_fig3_all_combinations", 10, 7)

## ---- FIGURE 4: threshold robustness ---------------------------
thr_seq <- seq(0, 0.5, by = 0.025)
rob <- rbindlist(lapply(names(MALIG), function(mn) {
  d <- md[MALIG[[mn]], ]; ok <- paired_patients(d); d <- d[d$patient %in% ok, ]
  if (!nrow(d)) return(NULL)
  rbindlist(lapply(thr_seq, function(t) {
    d$cyc <- as.integer(d$G2M_final > t)
    tab <- table(factor(d$region, levels = REGIONS), factor(d$cyc, levels = c(0, 1)))
    if (any(rowSums(tab) == 0)) return(NULL)
    ft <- fisher.test(tab)
    data.table(malignant_def = mn, thr = t, OR = unname(ft$estimate),
               lo = ft$conf.int[1], hi = ft$conf.int[2])
  }))
}))
write.table(rob, file.path(TAB_DIR, "49_threshold_curve.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
f4 <- ggplot(rob, aes(thr, OR, colour = malignant_def, fill = malignant_def)) +
  geom_hline(yintercept = 1, linetype = 2, colour = "grey40") +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = .15, colour = NA) +
  geom_line(linewidth = .8) +
  geom_vline(xintercept = G2M_THR, linetype = 3) +
  scale_y_log10() +
  labs(title = "The result does not depend on the threshold",
       subtitle = paste0("Paired patients only. Dotted line = chosen cut (", G2M_THR, ").\n",
                         "strict stays at 1 across the range; cnv_cd45 sits below it throughout."),
       x = "G2M score threshold", y = "odds ratio (periphery vs core)",
       colour = "malignant call", fill = "malignant call")
put(f4, "49_fig4_threshold_robustness", 9, 5.5)

## ---- FIGURE 5: classifier-free marker anchor ------------------
ens <- map$ensembl[match(c("MKI67", "TOP2A", "CDK1", "CCNB1", "MAP4K4"), map$symbol)]
gn <- c("MKI67", "TOP2A", "CDK1", "CCNB1")[!is.na(ens) & ens %in% rownames(srt)]
ens <- ens[!is.na(ens) & ens %in% rownames(srt)]
ex <- GetAssayData(srt, layer = "data")[ens, , drop = FALSE]
rownames(ex) <- gn
anch <- rbindlist(lapply(names(MALIG), function(mn) {
  d <- md[MALIG[[mn]], ]; ok <- paired_patients(d); d <- d[d$patient %in% ok, ]
  if (!nrow(d)) return(NULL)
  rbindlist(lapply(REGIONS, function(r) {
    cells <- rownames(d)[d$region == r]
    rbindlist(lapply(gn, function(g) {
      ci <- wilson(sum(ex[g, cells] > 0), length(cells))
      data.table(malignant_def = mn, region = r, gene = g, n = length(cells),
                 frac = ci[1], lo = ci[2], hi = ci[3],
                 med_genes = median(d$NumberDetectedGenes[d$region == r], na.rm = TRUE))
    }))
  }))
}))
anch[, region := factor(region, levels = REGIONS)]
dep <- unique(anch[, .(malignant_def, region, med_genes)])
f5 <- ggplot(anch, aes(gene, frac, fill = region)) +
  geom_col(position = position_dodge(.78), width = .7) +
  geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(.78), width = .18) +
  scale_fill_manual(values = PAL) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  facet_wrap(~malignant_def) +
  labs(title = "Proliferation marker detection -- no cell cycle classifier",
       subtitle = paste0("Fraction of malignant cells with a detected transcript. Paired patients only.\n",
                         "Median genes detected per cell: ",
                         paste(sprintf("%s %s %.0f", dep$malignant_def, dep$region, dep$med_genes),
                               collapse = "; ")),
       y = "cells with transcript detected", x = NULL)
put(f5, "49_fig5_marker_anchor", 10, 5.5)

## ---- FIGURES 6-8: cell cycle phase distributions --------------
## The binary "cycling vs not" summary hides where a difference sits. G1/S/G2M
## side by side shows it, and shows whether any shift is in S (the call we know
## is unreliable in OPC/NPC-like cells) or in G2M (the one that survives marker
## validation).
phase_tab <- rbindlist(lapply(names(MALIG), function(mn) {
  d <- md[MALIG[[mn]], ]
  ok <- paired_patients(d)
  rbindlist(lapply(c("paired_only", "all_patients"), function(scope) {
    dd <- if (scope == "paired_only") d[d$patient %in% ok, ] else d
    if (!nrow(dd)) return(NULL)
    rbindlist(lapply(PHASE_DEFS, function(pdf_) {
      x <- data.table(region = dd$region, phase = as.character(dd[[pdf_]]))
      x <- x[!is.na(phase)]
      if (!nrow(x)) return(NULL)
      out <- x[, .(n = .N), by = .(region, phase)]
      out[, `:=`(malignant_def = mn, scope = scope, phase_def = pdf_)]
      out
    }))
  }))
}))
phase_tab[, frac := n / sum(n), by = .(malignant_def, scope, phase_def, region)]
phase_tab[, phase := factor(phase, levels = c("G1", "S", "G2M"))]
phase_tab[, region := factor(region, levels = REGIONS)]

## chi-square on each 3 x 2 table, plus the per-phase counts
ptests <- phase_tab[, {
  m <- matrix(0, 2, 3, dimnames = list(REGIONS, c("G1", "S", "G2M")))
  for (r in REGIONS) for (ph in c("G1", "S", "G2M")) {
    v <- n[region == r & phase == ph]
    m[r, ph] <- if (length(v)) v else 0
  }
  m <- m[, colSums(m) > 0, drop = FALSE]
  ct <- suppressWarnings(try(chisq.test(m), silent = TRUE))
  .(p_chisq = if (inherits(ct, "try-error")) NA_real_ else ct$p.value,
    n_center = sum(m["center", ]), n_periph = sum(m["periphery", ]))
}, by = .(malignant_def, scope, phase_def)]
ptests[, txt := sprintf("p = %s\nn %d vs %d", signif(p_chisq, 2), n_center, n_periph)]

hr("PHASE DISTRIBUTIONS, core vs periphery")
print(dcast(phase_tab, malignant_def + scope + phase_def + phase ~ region,
            value.var = "frac")[, lapply(.SD, function(x)
              if (is.numeric(x)) round(x, 4) else x)], row.names = FALSE)
print(ptests[order(malignant_def, scope, phase_def)], row.names = FALSE)
write.table(phase_tab, file.path(TAB_DIR, "49_phase_distributions.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(ptests, file.path(TAB_DIR, "49_phase_tests.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

PHPAL <- c(G1 = "#B8C4CE", S = "#6BA292", G2M = "#C4552B")

## Figure 6: the primary phase comparison -- our absolute call, valid scope
d6 <- phase_tab[phase_def == "phase_abs" & scope == "paired_only"]
t6 <- ptests[phase_def == "phase_abs" & scope == "paired_only"]
f6 <- ggplot(d6, aes(region, frac, fill = phase)) +
  geom_col(width = .62) +
  geom_text(aes(label = ifelse(frac > .04, sprintf("%.1f%%", 100 * frac), "")),
            position = position_stack(vjust = .5), size = 3, colour = "grey15") +
  geom_text(data = t6, aes(x = 1.5, y = 1.06, label = txt), inherit.aes = FALSE,
            size = 3) +
  scale_fill_manual(values = PHPAL) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  expand_limits(y = 1.16) +
  facet_wrap(~malignant_def) +
  labs(title = "Cell cycle phase distribution, core vs periphery",
       subtitle = sprintf(paste0("Absolute thresholds (G2M > %.2f, S > %.2f). ",
                                 "Patients with cells in both regions only.\n",
                                 "Chi-square on the 3x2 table."), G2M_THR, S_THR),
       y = "proportion of malignant cells", x = NULL, fill = NULL)
put(f6, "49_fig6_phase_distribution", 10, 5.5)

## Figure 7: per-phase fractions with intervals -- stacked bars hide overlap
p7 <- copy(phase_tab[scope == "paired_only"])
p7[, tot := sum(n), by = .(malignant_def, phase_def, region)]
p7[, c("est", "lo", "hi") := as.list(wilson(n, tot)), by = seq_len(nrow(p7))]
f7 <- ggplot(p7, aes(phase, est, fill = region)) +
  geom_col(position = position_dodge(.75), width = .68) +
  geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(.75), width = .18) +
  scale_fill_manual(values = PAL) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  facet_grid(malignant_def ~ phase_def) +
  labs(title = "Phase fractions with 95% intervals",
       subtitle = paste0("Paired patients only. Each phase gets its own interval so overlap is ",
                         "visible;\nstacked bars make a difference look certain when it is not."),
       y = "proportion of malignant cells", x = NULL)
put(f7, "49_fig7_phase_fractions_ci", 11, 7)

## Figure 8: does the conclusion depend on the phase definition or the scope?
f8 <- ggplot(phase_tab, aes(region, frac, fill = phase)) +
  geom_col(width = .65) +
  geom_text(data = ptests, aes(x = 1.5, y = 1.06, label = txt), inherit.aes = FALSE,
            size = 2.4) +
  scale_fill_manual(values = PHPAL) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  expand_limits(y = 1.2) +
  facet_grid(scope + malignant_def ~ phase_def) +
  labs(title = "Phase distribution under every definition and pooling scope",
       subtitle = paste0("Rows: which patients are pooled, then malignant call. ",
                         "Columns: phase definition.\n",
                         "Only the paired_only rows are valid comparisons; ",
                         "all_patients includes patient 609, which has no core sample."),
       y = "proportion of malignant cells", x = NULL, fill = NULL)
put(f8, "49_fig8_phase_all_combinations", 11, 12)

dev.off()
write.table(anch, file.path(TAB_DIR, "49_marker_anchor.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
## ---- per-cell export for the plotting layer -------------------
## Everything the figure code needs, tidy and small enough to move to a laptop.
## Figure design wants fast iteration; recomputing a Seurat object on a cluster
## to change a font size does not qualify.
cells_out <- data.table(
  cell = rownames(md), patient = md$patient, region = as.character(md$region),
  G2M = md$G2M_final, S = md$S_final,
  phase_abs = md$phase_abs, phase_relative = md$phase_relative,
  phase_authors = md$phase_authors,
  n_genes = md$NumberDetectedGenes,
  cnv_cd45 = MALIG$cnv_cd45, strict = MALIG$strict, author = MALIG$author)
cells_out <- cells_out[cnv_cd45 | strict | author]
write.table(cells_out, file.path(TAB_DIR, "49_cells.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
msg("wrote per-cell table: ", nrow(cells_out), " rows")

meta_out <- data.table(key = c("G2M_THR", "S_THR", "MIN_CELLS", "ref_set"),
                       value = c(G2M_THR, S_THR, MIN_CELLS, "cd45neg"))
write.table(meta_out, file.path(TAB_DIR, "49_params.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

msg("wrote ", PDF, " and per-panel PNGs")
msg("figure data exported to ", TAB_DIR, " -- run py/make_figures.py on it")
