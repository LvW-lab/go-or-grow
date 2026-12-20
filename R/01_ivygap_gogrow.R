## =====================================================================
## 01_ivygap_gogrow.R -- Phase 1 of the go/grow plan
##
##   Rscript R/01_ivygap_gogrow.R      (from the repository root)
##
## Question: is proliferation lower in margin (LE/IT) than in NECROSIS-FREE
## core (CT), in neuropathologist-annotated LCM bulk RNA-seq?
##
## What this arm can and cannot do:
##   CAN  -- settle how much of any core-vs-margin proliferation difference is
##           driven by necrotic/perinecrotic core regions, because Ivy GAP is
##           the only resource that annotates them separately.
##   CAN  -- test an ORDERED gradient LE -> IT -> CT, which is stronger than a
##           two-group contrast and insensitive to where the boundary is drawn.
##   CANNOT -- give a per-cell answer. These are bulk LCM samples, so LE and IT
##           are diluted with normal brain. The dilution-adjusted result here
##           is a bound, not a measurement. Phases 2-4 (single cell) do that.
## =====================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(tibble)
})

source(file.path(Sys.getenv("GOGROW_R", unset = "R"), "paths.R"))
IVY_DIR <- file.path(DATA_ROOT, "ivygap")
OUT     <- file.path(RESULTS_ROOT, "ivygap")
FIG     <- file.path(OUT, "figures"); TAB <- file.path(OUT, "tables")
invisible(lapply(c(OUT, FIG, TAB), dir.create, recursive = TRUE, showWarnings = FALSE))
set.seed(42)

ivy  <- readRDS(file.path(IVY_DIR, "ivygap.rds"))
mat  <- ivy$fpkm
samp <- ivy$samples

## =====================================================================
## 1. Expression matrix hygiene
## =====================================================================
## Duplicate gene symbols would be counted twice by any gene-set score.
## Collapse to the copy with the highest mean expression.
dup <- sum(duplicated(rownames(mat)))
if (dup > 0) {
  message("collapsing ", dup, " duplicate gene symbols (keeping highest mean)")
  o   <- order(rowMeans(mat, na.rm = TRUE), decreasing = TRUE)
  mat <- mat[o, ]
  mat <- mat[!duplicated(rownames(mat)), ]
}
mat <- mat[!is.na(rownames(mat)) & rownames(mat) != "", ]
## FPKM -> log space. Not counts: never hand this to DESeq2/edgeR.
lg <- log2(mat + 1)
## Drop genes that are effectively absent -- they add noise to z-scores.
lg <- lg[rowMeans(lg > 0.5) > 0.1, ]
cat(sprintf("expression: %d genes x %d samples\n", nrow(lg), ncol(lg)))

## =====================================================================
## 2. Gene sets
## =====================================================================
GS <- list(
  PROLIF = c("MKI67","TOP2A","CDK1","CCNB1","CCNB2","BIRC5","ZWINT","UBE2C",
             "RRM2","TYMS","PCNA","AURKA","AURKB","CENPF","ASPM","NUSAP1",
             "TPX2","PLK1","CDC20","KIF20A","TK1","MCM2","GINS2","PTTG1"),
  ## G2M only -- a tighter, less mitogen-responsive readout than the union
  G2M    = c("CCNB1","CCNB2","CDK1","PLK1","AURKA","AURKB","BUB1","CDC20",
             "KIF20A","TPX2","TOP2A","UBE2C","CENPF","NUSAP1"),
  HYPOXIA = c("VEGFA","ADM","NDRG1","CA9","SLC2A1","HILPDA","BNIP3","PGK1",
              "LDHA","ANGPTL4","EGLN3","P4HA1","DDIT3","ALDOA","ENO1"),
  ## normal brain parenchyma -- the DILUTION axis for LE/IT
  NEURONAL = c("SNAP25","SYT1","RBFOX3","NEFL","NEFM","SYN1","STMN2","MAP2",
               "CAMK2A","GRIN1","GRIN2B","GABRA1","SLC17A7","NRGN","THY1"),
  OLIGO    = c("MBP","PLP1","MOG","MAG","CNP","MOBP","CLDN11","TF","ERMN"),
  ## malignant/stem compartment -- the numerator of a purity proxy
  TUMOUR   = c("SOX2","OLIG2","PTPRZ1","BCAN","FABP7","CD44","CHI3L1","EGFR",
               "NES","POU3F2","SALL2","GFAP","VIM"),
  ## explicit invasion/migration program, for the H2-style check below
  INVASION = c("CD44","ITGB1","ITGA5","FN1","TNC","MMP2","MMP14","TIMP1",
               "SPARC","SERPINE1","PLAU","PLAUR","CTGF","THBS1","LGALS1")
)

zscore_set <- function(lg, genes) {
  g <- intersect(genes, rownames(lg))
  if (length(g) < 4) return(rep(NA_real_, ncol(lg)))
  z <- t(scale(t(lg[g, , drop = FALSE])))       # z per gene across samples
  colMeans(z, na.rm = TRUE)
}
scores <- as.data.frame(lapply(GS, function(g) zscore_set(lg, g)))
cat("\ngene set coverage:\n")
print(sapply(GS, function(g) sprintf("%d/%d", length(intersect(g, rownames(lg))), length(g))))

## =====================================================================
## 3. Sample table, structure parsing, and STUDY SEPARATION
## =====================================================================
## structure_abbreviation is COMPOUND: "CT-reference-histology",
## "CT-control-PDGFRA", "CTpan-ID2", "LE-reference-histology".
## Two different things are encoded:
##   (i)  the anatomic structure, as the first token
##   (ii) which Ivy GAP SUB-STUDY the sample came from
##
## Ivy GAP contains two RNA-seq studies and they are NOT interchangeable:
##
##   "reference-histology"  -- the ANATOMIC STRUCTURES study. LCM guided purely
##                             by H&E morphology. 122 samples / 10 tumours.
##                             This is the one designed for regional
##                             comparison, and the only one that samples LE
##                             and IT at all.
##
##   "<gene>" / "control-<gene>" -- the CANCER STEM CELL study. LCM guided by
##                             in situ hybridisation for a candidate gene
##                             (PDGFRA, PROM1, CD44, ...), sampling
##                             ISH-positive regions and matched controls.
##                             Confined to core sub-structures.
##
## Pooling them would compare morphology-selected margin against
## EXPRESSION-SELECTED core -- selecting core samples on genes that correlate
## with proliferation, then concluding core proliferates more. Circular.
## The primary analysis therefore uses reference-histology ONLY.
d_all <- samp %>%
  mutate(
    structure = sub("^([A-Za-z]+)(-.*)?$", "\\1", structure_abbreviation),
    study = case_when(
      grepl("reference-histology", structure_abbreviation) ~ "reference_histology",
      grepl("-control-", structure_abbreviation)           ~ "csc_control",
      TRUE                                                 ~ "csc_targeted")
  ) %>%
  bind_cols(scores) %>%
  mutate(
    region = case_when(
      structure == "CT"                        ~ "core",        # necrosis-free
      structure %in% c("LE","IT")              ~ "margin",
      structure %in% c("CTpan","CTpnz","CTne") ~ "necrotic",
      TRUE                                     ~ "other"),      # CTmvp, CThbv
    axis_rank = case_when(structure == "LE" ~ 1L,
                          structure == "IT" ~ 2L,
                          structure == "CT" ~ 3L,
                          TRUE ~ NA_integer_),
    ## dilution proxy: malignant signal minus normal-brain signal
    purity_proxy = TUMOUR - (NEURONAL + OLIGO) / 2
  )

cat("\nsamples by study x structure:\n")
print(table(d_all$study, d_all$structure))

## ---- PRIMARY SUBSET ----
d <- d_all %>% filter(study == "reference_histology")
cat(sprintf("\nPRIMARY SUBSET (anatomic structures study): %d samples, %d tumours\n",
            nrow(d), n_distinct(d$tumor_id)))
print(table(d$structure))
cat("\nregion:\n"); print(table(d$region))
cat("\nNOTE: CTpnz and CTne do not appear in the reference-histology study,\n")
cat("so necrosis stratification here rests on CTpan (pseudopalisading cells\n")
cat("around necrosis). CTpnz samples exist only in the CSC study and are\n")
cat("used as a secondary check.\n")

## THE POWER QUESTION: how many tumours contribute BOTH a clean core and a
## margin sample? That, not 270, is the sample size for the paired test.
paired_tumours <- d %>% filter(region %in% c("core","margin")) %>%
  group_by(tumor_id) %>%
  summarise(has_core = any(region == "core"),
            has_margin = any(region == "margin"),
            n_core = sum(region == "core"), n_margin = sum(region == "margin"),
            .groups = "drop") %>%
  filter(has_core & has_margin)
cat(sprintf("\ntumours with BOTH core and margin: %d of %d\n",
            nrow(paired_tumours), n_distinct(d$tumor_id)))
print(as.data.frame(paired_tumours), row.names = FALSE)
if (nrow(paired_tumours) < 3)
  stop("too few paired tumours for the primary test -- inspect the table above")
readr::write_csv(d_all, file.path(TAB, "ivygap_sample_scores.csv"))

## =====================================================================
## 4. Descriptive: proliferation by structure
## =====================================================================
desc <- d %>% group_by(structure) %>%
  summarise(n = n(),
            prolif = median(PROLIF, na.rm = TRUE),
            g2m    = median(G2M, na.rm = TRUE),
            hypox  = median(HYPOXIA, na.rm = TRUE),
            purity = median(purity_proxy, na.rm = TRUE), .groups = "drop") %>%
  arrange(prolif)
cat("\n=========== proliferation by structure ===========\n")
print(as.data.frame(desc %>% mutate(across(where(is.numeric), ~round(.x, 3)))),
      row.names = FALSE)

## =====================================================================
## 5. PRIMARY: core (CT, necrosis-free) vs margin (LE+IT), paired by tumour
## =====================================================================
cat("\n=========== (A) PRIMARY: necrosis-free core vs margin ===========\n")
pair <- d %>% filter(region %in% c("core","margin"),
                     tumor_id %in% paired_tumours$tumor_id) %>%
  group_by(tumor_id, region) %>%
  summarise(across(c(PROLIF, G2M, HYPOXIA, purity_proxy),
                   ~mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  pivot_wider(names_from = region,
              values_from = c(PROLIF, G2M, HYPOXIA, purity_proxy)) %>%
  mutate(d_prolif = PROLIF_margin - PROLIF_core,
         d_g2m    = G2M_margin    - G2M_core,
         d_purity = purity_proxy_margin - purity_proxy_core)

cat(sprintf("paired tumours: %d\n", nrow(pair)))
cat(sprintf("median delta PROLIF (margin - core): %+.3f\n", median(pair$d_prolif)))
print(wilcox.test(pair$PROLIF_margin, pair$PROLIF_core, paired = TRUE))
cat(sprintf("median delta G2M (margin - core): %+.3f\n", median(pair$d_g2m)))
print(wilcox.test(pair$G2M_margin, pair$G2M_core, paired = TRUE))

## ---- the dilution question, stated as an explicit bound ----
## If the proliferation deficit is entirely dilution, then d_prolif should be
## fully predicted by d_purity, and the INTERCEPT (deficit at equal purity)
## should be zero. That intercept is the dilution-adjusted effect.
cat("\n--- how much of the deficit is dilution? ---\n")
if (nrow(pair) >= 5) {
  m <- lm(d_prolif ~ d_purity, data = pair)
  s <- summary(m)
  cat(sprintf("slope     %+.3f (p %.4f)   R2 %.2f\n",
              coef(m)[2], s$coefficients[2,4], s$r.squared))
  cat(sprintf("intercept %+.3f (p %.4f)  <- deficit NOT explained by purity\n",
              coef(m)[1], s$coefficients[1,4]))
  cat(sprintf("           95%% CI [%+.3f, %+.3f]\n",
              confint(m)[1,1], confint(m)[1,2]))
  cat("If the CI includes 0, the regional difference is consistent with pure\n")
  cat("dilution and provides NO evidence for go-or-grow.\n")
}

## =====================================================================
## 6. NECROSIS SENSITIVITY -- the reason to use Ivy GAP at all
## =====================================================================
cat("\n=========== (B) NECROSIS SENSITIVITY ===========\n")
alt <- d %>%
  mutate(region2 = case_when(
    structure %in% c("CT","CTpan","CTpnz","CTne") ~ "core_incl_necrosis",
    structure %in% c("LE","IT")                   ~ "margin",
    TRUE ~ "other")) %>%
  filter(region2 != "other") %>%
  group_by(tumor_id, region2) %>%
  summarise(PROLIF = mean(PROLIF, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = region2, values_from = PROLIF) %>%
  filter(!is.na(core_incl_necrosis), !is.na(margin)) %>%
  mutate(d = margin - core_incl_necrosis)

cat(sprintf("paired tumours: %d\n", nrow(alt)))
cat(sprintf("median delta with necrotic regions INCLUDED in core: %+.3f\n",
            median(alt$d)))
cat(sprintf("median delta with necrotic regions EXCLUDED (primary): %+.3f\n",
            median(pair$d_prolif)))
cat("\nIf the gap is much larger when necrosis is included, the apparent\n")
cat("'core proliferates more' effect is partly an artefact of comparing\n")
cat("margin against a core that contains non-proliferating necrotic tissue.\n")

## necrotic sub-structures in their own right
cat("\nproliferation by core sub-structure:\n")
print(d %>% filter(grepl("^CT", structure)) %>%
        group_by(structure) %>%
        summarise(n = n(), prolif = round(median(PROLIF, na.rm=TRUE), 3),
                  hypoxia = round(median(HYPOXIA, na.rm=TRUE), 3),
                  .groups = "drop") %>% as.data.frame(), row.names = FALSE)

## =====================================================================
## 6b. Secondary: CTpnz, which exists only in the CSC study
## =====================================================================
## Compare core sub-structures WITHIN the CSC study, where selection is at
## least internally consistent. This cannot be pooled with the primary result
## but it does test whether perinecrotic tissue behaves like pseudopalisading
## tissue -- relevant to how "necrotic core" should be defined generally.
csc <- d_all %>% filter(study != "reference_histology", grepl("^CT", structure))
if (nrow(csc) > 20) {
  cat("\n=========== (B2) core sub-structures, CSC study ===========\n")
  print(csc %>% group_by(structure) %>%
          summarise(n = n(),
                    prolif = round(median(PROLIF, na.rm = TRUE), 3),
                    hypoxia = round(median(HYPOXIA, na.rm = TRUE), 3),
                    .groups = "drop") %>% as.data.frame(), row.names = FALSE)
  cat("Selection here was ISH-guided, so treat as descriptive only.\n")
}

## =====================================================================
## 7. ORDERED GRADIENT TEST  LE -> IT -> CT
## =====================================================================
## Stronger than a two-group contrast and independent of where you draw the
## core/margin boundary. Null built by permuting structure labels WITHIN
## tumour, which preserves between-tumour differences in overall expression.
cat("\n=========== (C) ORDERED GRADIENT LE -> IT -> CT ===========\n")
g <- d %>% filter(!is.na(axis_rank))
obs_rho <- cor(g$axis_rank, g$PROLIF, method = "spearman", use = "complete.obs")

perm_within_tumour <- function(df, n = 4999) {
  replicate(n, {
    p <- df %>% group_by(tumor_id) %>%
      mutate(axis_perm = sample(axis_rank)) %>% ungroup()
    cor(p$axis_perm, p$PROLIF, method = "spearman", use = "complete.obs")
  })
}
null_rho <- perm_within_tumour(g)
p_perm <- (sum(abs(null_rho) >= abs(obs_rho)) + 1) / (length(null_rho) + 1)
cat(sprintf("Spearman(axis_rank, PROLIF) = %+.3f\n", obs_rho))
cat(sprintf("within-tumour permutation p = %.4f  (positive = rises toward core)\n",
            p_perm))
cat(sprintf("n = %d samples from %d tumours\n", nrow(g), n_distinct(g$tumor_id)))

## Same gradient for the dilution proxy. If purity rises along the identical
## axis with a similar magnitude, the proliferation gradient is not
## independent evidence.
rho_pur <- cor(g$axis_rank, g$purity_proxy, method = "spearman", use = "complete.obs")
cat(sprintf("\nSpearman(axis_rank, purity_proxy) = %+.3f\n", rho_pur))
cat("Compare the two: a proliferation gradient no steeper than the purity\n")
cat("gradient is what dilution alone predicts.\n")

## partial correlation, proliferation vs axis controlling for purity
r_pp <- cor(g$PROLIF, g$purity_proxy, method = "spearman", use = "complete.obs")
partial <- (obs_rho - rho_pur * r_pp) / sqrt((1 - rho_pur^2) * (1 - r_pp^2))
cat(sprintf("partial Spearman (axis vs PROLIF | purity) = %+.3f\n", partial))

## =====================================================================
## 8. Mixed model, if lme4 is available
## =====================================================================
if (requireNamespace("lme4", quietly = TRUE)) {
  cat("\n=========== (D) MIXED MODEL ===========\n")
  md <- d %>% filter(region %in% c("core","margin")) %>%
    mutate(region = factor(region, levels = c("core","margin")))
  m1 <- lme4::lmer(PROLIF ~ region + (1 | tumor_id), data = md)
  m2 <- lme4::lmer(PROLIF ~ region + purity_proxy + HYPOXIA + (1 | tumor_id), data = md)
  cat("\n-- unadjusted --\n");            print(summary(m1)$coefficients)
  cat("\n-- adjusted for purity + hypoxia --\n"); print(summary(m2)$coefficients)
  cat("\nThe region coefficient in the ADJUSTED model is the quantity of\n")
  cat("interest. Compare it against the unadjusted one: the shrinkage is the\n")
  cat("share of the raw effect attributable to dilution and hypoxia.\n")
  if (requireNamespace("lmerTest", quietly = TRUE)) {
    m2t <- lmerTest::lmer(PROLIF ~ region + purity_proxy + HYPOXIA + (1|tumor_id),
                          data = md)
    print(summary(m2t)$coefficients)
  } else message("install lmerTest for p-values on the mixed model")
} else message("\nlme4 not installed -- skipping mixed models ",
               "(paired tests above are the fallback)")

## =====================================================================
## 9. H2-style check: is proliferation anti-correlated with invasion?
## =====================================================================
## Weak at bulk level -- a negative correlation across samples could simply
## mean margin samples have more stroma. Included as a pointer for the
## single-cell phase, NOT as a test of the hypothesis.
cat("\n=========== (E) invasion vs proliferation (exploratory) ===========\n")
ct_only <- d %>% filter(structure == "CT")
cat(sprintf("within CT samples only: Spearman(INVASION, PROLIF) = %+.3f (n=%d)\n",
            cor(ct_only$INVASION, ct_only$PROLIF, method = "spearman",
                use = "complete.obs"), nrow(ct_only)))
cat("Restricting to CT holds region roughly constant, so this is less\n")
cat("confounded than the across-region version -- but it is still bulk, and\n")
cat("both scores come from the same library. Treat as hypothesis-generating.\n")

## =====================================================================
## 10. Figures
## =====================================================================
theme_set(theme_bw(base_size = 11))
lvl <- c("LE","IT","CT","CThbv","CTmvp","CTpnz","CTpan","CTne")
lvl <- lvl[lvl %in% unique(d$structure)]
pd  <- d %>% filter(structure %in% lvl) %>%
  mutate(structure = factor(structure, levels = lvl),
         necrotic = structure %in% c("CTpnz","CTpan","CTne"))

p1 <- ggplot(pd, aes(structure, PROLIF, fill = necrotic)) +
  geom_boxplot(outlier.size = .6) +
  scale_fill_manual(values = c("grey80","indianred"),
                    labels = c("non-necrotic","necrotic")) +
  labs(x = NULL, y = "proliferation score", fill = NULL,
       title = "Ivy GAP: proliferation by annotated structure",
       subtitle = "margin (LE, IT) -> core (CT) -> core necrotic sub-features")
try(ggsave(file.path(FIG, "ivygap_prolif_by_structure.pdf"), p1, width = 8, height = 5))

p2 <- ggplot(pd %>% filter(structure %in% c("LE","IT","CT")),
             aes(structure, PROLIF, group = tumor_id)) +
  geom_line(alpha = .3) + geom_point(alpha = .5) +
  stat_summary(aes(group = 1), fun = median, geom = "line",
               colour = "indianred", linewidth = 1.2) +
  labs(x = NULL, y = "proliferation score",
       title = "Within-tumour gradient, margin to core")
try(ggsave(file.path(FIG, "ivygap_gradient.pdf"), p2, width = 6, height = 5))

p3 <- ggplot(pair, aes(d_purity, d_prolif)) +
  geom_point() + geom_smooth(method = "lm", se = TRUE) +
  geom_hline(yintercept = 0, linetype = 2) + geom_vline(xintercept = 0, linetype = 2) +
  labs(x = "purity difference (margin - core)",
       y = "proliferation difference (margin - core)",
       title = "Is the proliferation deficit just dilution?",
       subtitle = "intercept = deficit at equal purity")
try(ggsave(file.path(FIG, "ivygap_dilution.pdf"), p3, width = 6, height = 5))

saveRDS(list(scores = d, paired = pair, gradient = list(rho = obs_rho, p = p_perm)),
        file.path(OUT, "ivygap_results.rds"))
cat("\ndone. results in ", normalizePath(OUT), "\n")
