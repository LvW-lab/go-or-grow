# ============================================================
# 50_ivygap_export.R -- tidy export of the Ivy GAP arm for the figure layer.
#
# Recomputes the per-sample module scores from data/ivygap/ivygap.rds and
# VALIDATES them against the structure means the original run reported
# (PROLIF: LE -1.788, CTpan -0.610, IT 0.051, CT 0.698, CTmvp 0.739). Several
# plausible scoring variants are tried and the one that reproduces those means
# is used -- so the exported numbers are the same ones the earlier analysis
# was based on, not a lookalike.
#
# Writes, for every gene set (PROLIF and INVASION included):
#   ivygap_samples.tsv    per sample: tumour, study, structure, region, axis, scores
#   ivygap_structure.tsv  per structure: n, mean, sd, sem
#   ivygap_pairwise.tsv   structure-vs-structure p, WITHIN-TUMOUR permutation
#   ivygap_gradient.tsv   Spearman rho along LE->IT->CT with permutation p
#   ivygap_pairs.tsv      paired core-vs-margin deltas per tumour
#
# All p-values come from permutations that shuffle labels WITHIN tumour. The
# unit of replication in this project is the tumour, never the sample; a naive
# rank-sum across 122 samples from 10 tumours would be anticonservative in
# exactly the way the single-cell arm spent so long unpicking.
# ============================================================
source(file.path(Sys.getenv("GOGROW_R", unset = "R"), "paths.R"))
OUT     <- file.path(RESULTS_ROOT, "ivygap", "tables")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
F_RDS   <- file.path(DATA_ROOT, "ivygap", "ivygap.rds")
if (!file.exists(F_RDS)) stop("not found: ", F_RDS)

source(file.path(R_DIR, "gene_sets_resolve.R"))
GENE_SETS <- resolve_gene_sets(R_DIR)
SEED <- 20260810; set.seed(SEED)
N_PERM <- as.integer(Sys.getenv("N_PERM", unset = "10000"))
msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")
hr  <- function(x) cat("\n=========== ", x, " ===========\n", sep = "")

obj <- readRDS(F_RDS)
expr <- if (is.list(obj) && !is.null(obj$expr)) obj$expr else obj[[1]]
meta <- if (is.list(obj) && !is.null(obj$meta)) obj$meta else obj[[2]]
if (is.null(dim(expr))) stop("could not find an expression matrix in ", F_RDS,
                             " -- object names: ", paste(names(obj), collapse = ", "))
msg("expression: ", nrow(expr), " genes x ", ncol(expr), " samples")

## ---- structure / study parsing -------------------------------
sa <- as.character(meta$structure_abbreviation)
study <- ifelse(grepl("reference-histology$", sa), "reference_histology",
         ifelse(grepl("^CT-control-", sa), "csc_control", "csc_targeted"))
structure <- sub("-.*$", "", sa)
tumour <- as.character(meta$tumor_id)
prim <- study == "reference_histology"
msg("reference-histology samples: ", sum(prim), " from ",
    length(unique(tumour[prim])), " tumours")
print(table(structure[prim]))

## ---- scoring, with validation --------------------------------
## Target means from the original run; whichever variant reproduces them is the
## scoring the earlier analysis used.
TARGET <- c(LE = -1.788, CTpan = -0.610, IT = 0.051, CT = 0.698, CTmvp = 0.739)

score_variant <- function(log2_transform, z_within_primary) {
  X <- if (log2_transform) log2(as.matrix(expr) + 1) else as.matrix(expr)
  idx <- if (z_within_primary) which(prim) else seq_len(ncol(X))
  mu <- rowMeans(X[, idx, drop = FALSE])
  sdv <- apply(X[, idx, drop = FALSE], 1, sd)
  keep <- is.finite(mu) & is.finite(sdv) & sdv > 0
  Z <- (X[keep, , drop = FALSE] - mu[keep]) / sdv[keep]
  function(genes) {
    g <- intersect(genes, rownames(Z))
    if (!length(g)) return(rep(NA_real_, ncol(Z)))
    colMeans(Z[g, , drop = FALSE])
  }
}

variants <- expand.grid(log2 = c(TRUE, FALSE), zprim = c(TRUE, FALSE))
best <- NULL
hr("scoring variant validation (target = the original run's PROLIF means)")
for (i in seq_len(nrow(variants))) {
  sc <- score_variant(variants$log2[i], variants$zprim[i])
  p <- sc(GENE_SETS$PROLIF)
  m <- tapply(p[prim], structure[prim], mean)
  m <- m[names(TARGET)]
  err <- mean(abs(m - TARGET), na.rm = TRUE)
  cat(sprintf("  log2=%-5s z_within_primary=%-5s  mean|error| = %.3f  (%s)\n",
              variants$log2[i], variants$zprim[i], err,
              paste(sprintf("%s %.2f", names(m), m), collapse = " ")))
  if (is.null(best) || err < best$err)
    best <- list(err = err, log2 = variants$log2[i], zprim = variants$zprim[i], sc = sc)
}
msg("chosen: log2=", best$log2, " z_within_primary=", best$zprim,
    "  mean absolute error ", round(best$err, 4))
if (best$err > 0.15)
  message("WARNING: no variant reproduces the original structure means within ",
          "0.15. The exported scores are NOT the ones the earlier analysis used ",
          "-- reconcile before using these figures.")

RAW_SCORES <- names(GENE_SETS)
S <- as.data.frame(lapply(GENE_SETS, best$sc))
names(S) <- RAW_SCORES

## ---- purity proxies ------------------------------------------
## TWO of them, deliberately, because they fail in different directions.
##
## purity_tumour -- the TUMOUR module score, i.e. the mean of z-scored
##   expression across 13 tumour-marker genes. This is what the original run
##   used. It is NOT a cell fraction: values are on a z scale centred near zero,
##   so "CT 0.379" means 0.38 SD above the cohort mean on tumour-marker
##   expression, not 38% tumour cells. Its weakness is circularity -- it is
##   computed from the same expression vector as PROLIF, and proliferating cells
##   ARE tumour cells, so adjusting for it can remove real biology alongside the
##   confound. That ambiguity is exactly why the -1.33 -> -0.02 collapse was
##   never fully interpretable.
##
## purity_estimate -- ESTIMATE (Yoshihara et al. 2013). Built from STROMAL and
##   IMMUNE signatures, i.e. from genes that should be ABSENT from tumour cells
##   rather than present. It is still expression-derived, but it shares almost
##   no genes with a proliferation module, which breaks most of the circularity.
##   This is the sensitivity check the earlier analysis lacked.
PURITY_TARGET <- c(LE = -2.682, CTpan = 0.686, IT = -0.895, CT = 0.379,
                   CTmvp = -0.082)

## The TUMOUR module score does NOT reproduce these (error ~0.85), so the
## original purity_proxy was something else. Rather than guess again, search a
## set of plausible definitions and pick whichever reproduces the published
## per-structure means -- the same validation strategy used for the scores.
##
## The shape of the target is the clue: it spans 3.4 units with LE at -2.7 and
## IT at -0.9, which a tumour-marker score cannot produce because such markers
## saturate. A proxy built from NORMAL-BRAIN markers and negated does produce
## it: LE is mostly cortex and IT is tumour infiltrating cortex, so both go
## sharply negative while CT and CTpan sit high.
sc <- best$sc
cand <- list(
  TUMOUR                  = S$TUMOUR,
  neg_NEURONAL            = -S$NEURONAL,
  neg_OLIGO               = -S$OLIGO,
  neg_normal_mean         = -(S$NEURONAL + S$OLIGO) / 2,
  neg_normal_sum          = -(S$NEURONAL + S$OLIGO),
  TUMOUR_minus_normal     = S$TUMOUR - (S$NEURONAL + S$OLIGO) / 2,
  TUMOUR_minus_NEURONAL   = S$TUMOUR - S$NEURONAL,
  TUMOUR_minus_normal_sum = S$TUMOUR - (S$NEURONAL + S$OLIGO))
## z-scored twins of each, in case the original standardised the proxy
cand <- c(cand, setNames(lapply(cand, function(v) as.numeric(scale(v))),
                         paste0("z_", names(cand))))

hr("purity proxy search (target = the original run's per-structure means)")
fit_tab <- do.call(rbind, lapply(names(cand), function(nm) {
  m <- tapply(cand[[nm]][prim], structure[prim], mean)[names(PURITY_TARGET)]
  data.frame(definition = nm, error = mean(abs(m - PURITY_TARGET), na.rm = TRUE),
             as.list(round(m, 3)), check.names = FALSE)
}))
fit_tab <- fit_tab[order(fit_tab$error), ]
print(head(fit_tab, 8), row.names = FALSE)
print(data.frame(definition = "TARGET", error = 0, as.list(PURITY_TARGET),
                 check.names = FALSE), row.names = FALSE)

## CONFIRMED from the original script (01_ivygap_gogrow.R line 135):
##     purity_proxy = TUMOUR - (NEURONAL + OLIGO) / 2
## i.e. tumour-marker expression minus half the normal-brain signal. That is
## `TUMOUR_minus_normal` below. The search above is retained as a diagnostic --
## it should now rank this definition first, and if it does not, the difference
## is in the SCORING (which variant of log2 / z-scaling), not in the formula.
PURITY_DEF <- Sys.getenv("PURITY_DEF", unset = "TUMOUR_minus_normal")
if (!PURITY_DEF %in% names(cand))
  stop("PURITY_DEF must be one of: ", paste(names(cand), collapse = ", "))
msg("purity definition: ", PURITY_DEF,
    "  (from 01_ivygap_gogrow.R line 135; override with PURITY_DEF=)")
if (fit_tab$definition[1] != PURITY_DEF)
  message("NOTE: the search ranks '", fit_tab$definition[1], "' ahead of the ",
          "definition the original script used. Since the formula is now known ",
          "for certain, that gap is a scoring difference, not a formula one -- ",
          "the residual error carries into the adjusted figures and should be ",
          "reported.")
S$purity_tumour <- cand[[PURITY_DEF]]
pm <- tapply(S$purity_tumour[prim], structure[prim],
             mean)[names(PURITY_TARGET)]
perr <- fit_tab$error[fit_tab$definition == PURITY_DEF][1]
if (perr > 0.15) {
  message("WARNING: even the best candidate misses the original means by ",
          round(perr, 3), ". The published purity_proxy is not among the ",
          "definitions searched. Run:")
  message("    grep -n 'purity' R/01_ivygap_gogrow.R")
  message("and set PURITY_DEF, or add the real definition to `cand` above. The ",
          "ESTIMATE proxy below is unaffected and does not depend on this.")
}

## ---- ESTIMATE ------------------------------------------------
## ssGSEA implemented directly (Barbie et al. 2009), the same rank-based
## enrichment statistic the estimate package uses internally. Two reasons not
## to call the package: estimateScore() fails here inside its own code
## ("object 'S' not found") after correctly matching 140/141 stromal and
## 141/141 immune genes, and its purity transform is fitted on Affymetrix
## arrays, so it is not calibrated for RNA-seq FPKM anyway.
##
## What this gives is the enrichment of stromal and immune signatures per
## sample. Purity is their negation: a sample rich in stroma and immune cells
## is poor in tumour. Absolute values are not on the package's published scale,
## so call these "stromal/immune signature enrichment" in the methods, not
## ESTIMATE scores. The ORDERING is what the adjustment uses, and that is
## exactly what ssGSEA defines.
hr("purity proxy 2: stromal/immune enrichment (ssGSEA)")
S$purity_estimate <- NA_real_
S$stromal_score <- NA_real_
S$immune_score  <- NA_real_
est_ok <- FALSE

ssgsea <- function(X, genes, alpha = 0.25) {
  gs <- intersect(genes, rownames(X))
  if (length(gs) < 10) return(rep(NA_real_, ncol(X)))
  inset_all <- rownames(X) %in% gs
  n_out <- sum(!inset_all)
  vapply(seq_len(ncol(X)), function(j) {
    r <- rank(X[, j], ties.method = "average")
    ord <- order(r, decreasing = TRUE)
    ins <- inset_all[ord]
    w <- r[ord]^alpha
    num <- cumsum(ifelse(ins, w, 0))
    den <- sum(w[ins])
    if (!is.finite(den) || den == 0) return(NA_real_)
    Pw <- num / den
    Pn <- cumsum(!ins) / n_out
    sum(Pw - Pn)
  }, numeric(1))
}

sig_file <- file.path(REF_DIR, "estimate_signatures.tsv")
gmt_file <- file.path(REF_DIR, "SI_geneset.gmt")
strom <- imm <- NULL
if (file.exists(sig_file)) {
  sg <- read.delim(sig_file, stringsAsFactors = FALSE)
  cn <- names(sg)
  strom <- toupper(trimws(sg[[grep("stromal", cn, ignore.case = TRUE)[1]]]))
  imm   <- toupper(trimws(sg[[grep("immune",  cn, ignore.case = TRUE)[1]]]))
} else if (requireNamespace("estimate", quietly = TRUE)) {
  g <- system.file("extdata", "SI_geneset.gmt", package = "estimate")
  if (nzchar(g) && file.exists(g)) gmt_file <- g
}
if (is.null(strom) && file.exists(gmt_file)) {
  ln <- strsplit(readLines(gmt_file), "\t")
  sets <- setNames(lapply(ln, function(x) toupper(trimws(x[-(1:2)]))),
                   vapply(ln, function(x) x[1], character(1)))
  strom <- sets[[grep("stromal", names(sets), ignore.case = TRUE)[1]]]
  imm   <- sets[[grep("immune",  names(sets), ignore.case = TRUE)[1]]]
}

if (!is.null(strom) && !is.null(imm)) {
  strom <- strom[nzchar(strom)]; imm <- imm[nzchar(imm)]
  Xr <- log2(as.matrix(expr) + 1)
  msg("signature genes present: stromal ", length(intersect(strom, rownames(Xr))),
      "/", length(strom), ", immune ",
      length(intersect(imm, rownames(Xr))), "/", length(imm))
  S$stromal_score <- ssgsea(Xr, strom)
  S$immune_score  <- ssgsea(Xr, imm)
  est <- S$stromal_score + S$immune_score
  ## NOT a purity proxy in brain. ESTIMATE assumes the non-tumour compartment
  ## is stroma + immune, which holds for carcinomas but not here: normal cortex
  ## is neurons and oligodendrocytes and carries almost no stromal or immune
  ## signature. So LE (nearly pure normal brain) scores as stroma-POOR and
  ## would be called high purity, while CTmvp (endothelium- and myeloid-rich
  ## but solidly tumour) scores low. Kept under an honest name as a
  ## vascular/immune content covariate, which is a real confound in its own
  ## right -- CTmvp is defined by microvascular proliferation.
  S$stromal_immune <- as.numeric(scale(est))
  S$purity_estimate <- as.numeric(scale(-est))   # retained for compatibility
  est_ok <- all(is.finite(S$stromal_immune))
  rm(Xr); gc()
}

if (!est_ok) {
  message("No stromal/immune signatures available -- run R/51_get_estimate.R ",
          "to write ", sig_file, ". Everything else still runs; the ",
          "ESTIMATE-adjusted models are skipped.")
} else {
  hr("purity proxy vs stromal/immune content, by structure")
  print(data.frame(structure = names(PURITY_TARGET),
                   purity = round(pm, 3),
                   stromal_immune = round(tapply(S$stromal_immune[prim],
                                                 structure[prim],
                                                 mean)[names(PURITY_TARGET)], 3)),
        row.names = FALSE)
  msg("Spearman(purity, stromal/immune) = ",
      round(cor(S$purity_tumour[prim], S$stromal_immune[prim],
                method = "spearman", use = "complete.obs"), 3))
  cat("\nThey do NOT measure the same thing, and should not. LE is nearly pure\n",
      "normal brain, which is neuronal rather than stromal, so it is\n",
      "stroma-POOR. CTmvp is defined by microvascular proliferation, so it is\n",
      "stroma-RICH while still being solidly tumour. Use stromal_immune as a\n",
      "vascular/immune covariate, never as a purity proxy in brain tissue.\n",
      sep = "")
}

## ---- IS THE PURITY PROXY CIRCULAR WITH PROLIFERATION? ----------
## The worry: purity_proxy and PROLIF come from one expression vector, so
## adjusting for purity might remove real proliferation biology. Test it
## directly rather than assuming, three ways.
hr("circularity of the purity proxy")

## 1. shared genes. If none, the correlation is not arithmetic.
shared <- intersect(union(GENE_SETS$TUMOUR,
                          union(GENE_SETS$NEURONAL, GENE_SETS$OLIGO)),
                    union(GENE_SETS$PROLIF, GENE_SETS$G2M))
msg("genes shared between the purity sets and PROLIF/G2M: ",
    if (length(shared)) paste(shared, collapse = ", ") else "NONE")

## 2. observed correlation
for (nm in c("PROLIF", "G2M", "INVASION")) {
  msg("Spearman(purity, ", nm, ") = ",
      round(cor(S$purity_tumour[prim], S[[nm]][prim], method = "spearman",
                use = "complete.obs"), 3))
}
if (est_ok)
  msg("Spearman(stromal/immune, PROLIF) = ",
      round(cor(S$stromal_immune[prim], S$PROLIF[prim], method = "spearman",
                use = "complete.obs"), 3))

## 3. the compositional null, the same device used in the single-cell arm.
## Replace the TUMOUR set with expression-matched random genes, rebuild the
## proxy, recorrelate. Two module scores from one library correlate even with
## zero shared biology; this says how much of the observed value that explains.
Xz <- NULL
nullr <- NA_real_
try({
  X <- log2(as.matrix(expr) + 1)
  mu <- rowMeans(X); sdv <- apply(X, 1, sd)
  keep <- is.finite(mu) & is.finite(sdv) & sdv > 0
  Xz <- (X[keep, ] - mu[keep]) / sdv[keep]
  mu <- mu[keep]
  br <- quantile(mu, seq(0, 1, length.out = 26)); br[1] <- -Inf; br[26] <- Inf
  bin <- cut(mu, br, labels = FALSE, include.lowest = TRUE)
  names(bin) <- rownames(Xz)
  bins <- split(names(bin), bin)
  q <- intersect(GENE_SETS$TUMOUR, rownames(Xz))
  qb <- bin[q]
  draws <- replicate(200, {
    g <- unlist(lapply(unique(qb), function(b) {
      k <- sum(qb == b); pool <- setdiff(bins[[as.character(b)]], q)
      if (length(pool) < k) pool <- setdiff(names(bin), q)
      sample(pool, min(k, length(pool)))
    }))
    fake <- colMeans(Xz[g, , drop = FALSE]) -
      (colMeans(Xz[intersect(GENE_SETS$NEURONAL, rownames(Xz)), , drop = FALSE]) +
       colMeans(Xz[intersect(GENE_SETS$OLIGO, rownames(Xz)), , drop = FALSE])) / 2
    cor(fake[prim], S$PROLIF[prim], method = "spearman", use = "complete.obs")
  })
  nullr <- mean(draws)
  msg("compositional null: an expression-matched random TUMOUR set gives ",
      "Spearman(purity, PROLIF) = ", round(nullr, 3),
      "  (95% range ", round(quantile(draws, .025), 3), " to ",
      round(quantile(draws, .975), 3), ")")
  rm(X, Xz); gc()
}, silent = TRUE)
cat("\nRead the three together. No shared genes plus an observed correlation\n",
    "well outside the null range means the purity-proliferation association is\n",
    "biological -- tumour-rich regions really do proliferate more -- and\n",
    "adjusting for purity is then removing the thing being measured, not just\n",
    "a technical confound. That is over-adjustment, and it makes the -1.33 ->\n",
    "-0.02 collapse an upper bound on dilution rather than an estimate of it.\n",
    sep = "")

S$purity <- S$purity_tumour   # primary, for backward compatibility
## ---- purity-adjusted scores ----------------------------------
## Residuals of score ~ purity + tumour, with the overall mean added back so the
## values stay on the original scale. This is the per-sample analogue of the
## adjustment that collapsed the Ivy GAP region coefficient from -1.33 to -0.02.
##
## A caveat that belongs on any figure using these: INVASION correlates with
## purity by construction (invasive regions hold fewer tumour cells), so
## adjusting it for purity removes real signal along with the confound. The raw
## and adjusted versions are both exported for that reason -- the pair is the
## result, not either one alone.
adjust <- function(v, pur) {
  d <- data.frame(v = v, pur = pur, tum = tumour)
  ok <- prim & is.finite(d$v) & is.finite(d$pur)
  out <- rep(NA_real_, length(v))
  if (sum(ok) < 10) return(out)
  fit <- lm(v ~ pur + tum, data = d[ok, ])
  out[ok] <- residuals(fit) + mean(d$v[ok])
  out
}
ADJ <- as.data.frame(lapply(RAW_SCORES, function(s) adjust(S[[s]], S$purity_tumour)))
names(ADJ) <- paste0(RAW_SCORES, "_adj")
S <- cbind(S, ADJ)
SCORES <- c(RAW_SCORES, names(ADJ))
if (est_ok) {
  ADJ2 <- as.data.frame(lapply(RAW_SCORES, function(s)
    adjust(S[[s]], S$stromal_immune)))
  names(ADJ2) <- paste0(RAW_SCORES, "_siadj")
  S <- cbind(S, ADJ2)
  SCORES <- c(SCORES, names(ADJ2))
}

samples <- data.frame(
  sample_id = colnames(expr), tumour = tumour, study = study,
  structure = structure,
  region = ifelse(structure == "CT", "core",
           ifelse(structure %in% c("LE", "IT"), "margin",
           ifelse(structure %in% c("CTpan", "CTpnz", "CTne"), "necrotic", "other"))),
  axis = ifelse(structure == "LE", 1L,
         ifelse(structure == "IT", 2L, ifelse(structure == "CT", 3L, NA_integer_))),
  S, stringsAsFactors = FALSE)
write.table(samples, file.path(OUT, "ivygap_samples.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
msg("wrote ivygap_samples.tsv (", nrow(samples), " rows)")

pd <- samples[samples$study == "reference_histology", ]
ORDER <- c("LE", "IT", "CT", "CTmvp", "CTpan")
pd <- pd[pd$structure %in% ORDER, ]
pd$structure <- factor(pd$structure, levels = ORDER)

## ---- per-structure summaries ---------------------------------
st <- do.call(rbind, lapply(SCORES, function(s)
  do.call(rbind, lapply(ORDER, function(k) {
    v <- pd[[s]][pd$structure == k]
    data.frame(score = s, structure = k, n = length(v), mean = mean(v),
               sd = sd(v), sem = sd(v) / sqrt(length(v)),
               n_tumours = length(unique(pd$tumour[pd$structure == k])))
  }))))
write.table(st, file.path(OUT, "ivygap_structure.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
hr("structure means"); print(st[st$score %in% c("PROLIF", "INVASION"), ], row.names = FALSE)

## ---- within-tumour permutation test between structures --------
## Shuffle the structure label among samples of the SAME tumour. This keeps
## every tumour's own level fixed, so the null is "structure carries no
## information beyond which tumour the sample came from".
perm_p <- function(df, s, a, b, n_perm = N_PERM) {
  d <- df[df$structure %in% c(a, b), ]
  d <- d[d$tumour %in% intersect(d$tumour[d$structure == a],
                                 d$tumour[d$structure == b]), ]
  if (!nrow(d) || length(unique(d$tumour)) < 2)
    return(c(diff = NA_real_, p = NA_real_, n_tum = length(unique(d$tumour))))
  obsv <- mean(d[[s]][d$structure == a]) - mean(d[[s]][d$structure == b])
  null <- replicate(n_perm, {
    lab <- unlist(lapply(split(as.character(d$structure), d$tumour), sample),
                  use.names = FALSE)
    ord <- unlist(split(seq_len(nrow(d)), d$tumour), use.names = FALSE)
    v <- d[[s]][ord]
    mean(v[lab == a]) - mean(v[lab == b])
  })
  c(diff = obsv, p = (sum(abs(null) >= abs(obsv)) + 1) / (n_perm + 1),
    n_tum = length(unique(d$tumour)))
}

pairs_grid <- t(combn(ORDER, 2))
pw <- do.call(rbind, lapply(SCORES, function(s)
  do.call(rbind, lapply(seq_len(nrow(pairs_grid)), function(i) {
    r <- perm_p(pd, s, pairs_grid[i, 1], pairs_grid[i, 2])
    data.frame(score = s, a = pairs_grid[i, 1], b = pairs_grid[i, 2],
               diff = unname(r["diff"]), p = unname(r["p"]),
               n_tumours = unname(r["n_tum"]))
  }))))
pw$p_adj <- ave(pw$p, pw$score, FUN = function(x) p.adjust(x, "BH"))
write.table(pw, file.path(OUT, "ivygap_pairwise.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
hr("pairwise, within-tumour permutation")
print(pw[pw$score %in% c("PROLIF", "INVASION"), ], row.names = FALSE)

## ---- gradient LE -> IT -> CT ---------------------------------
gr <- do.call(rbind, lapply(SCORES, function(s) {
  d <- pd[!is.na(pd$axis), ]
  rho <- cor(d$axis, d[[s]], method = "spearman")
  null <- replicate(N_PERM, {
    lab <- unlist(lapply(split(d$axis, d$tumour), sample), use.names = FALSE)
    ord <- unlist(split(seq_len(nrow(d)), d$tumour), use.names = FALSE)
    cor(lab, d[[s]][ord], method = "spearman")
  })
  data.frame(score = s, rho = rho, p = (sum(abs(null) >= abs(rho)) + 1) / (N_PERM + 1),
             n = nrow(d), n_tumours = length(unique(d$tumour)))
}))
write.table(gr, file.path(OUT, "ivygap_gradient.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
hr("gradient"); print(gr, row.names = FALSE)

## ---- paired core vs margin per tumour -------------------------
## THREE contrasts, because "margin" pools two different things. LE (leading
## edge) is mostly normal brain at the outer boundary; IT (infiltrating tumour)
## is tumour advancing into brain. They sit at different points on the axis and
## have different purity, so pooling them can hide a difference between them or
## manufacture one against CT.
CONTRASTS <- list(
  margin_vs_CT = c("LE", "IT"),
  LE_vs_CT     = "LE",
  IT_vs_CT     = "IT")

pr <- do.call(rbind, lapply(names(CONTRASTS), function(cn) {
  marg <- CONTRASTS[[cn]]
  do.call(rbind, lapply(SCORES, function(s) {
    d <- pd[pd$structure %in% c("CT", marg), ]
    d$grp <- ifelse(d$structure == "CT", "core", "margin")
    agg <- aggregate(d[[s]], by = list(tumour = d$tumour, grp = d$grp), FUN = mean)
    names(agg)[3] <- "value"
    w <- reshape(agg, idvar = "tumour", timevar = "grp", direction = "wide")
    w <- w[complete.cases(w), ]
    if (!nrow(w)) return(NULL)
    data.frame(contrast = cn, score = s, tumour = w$tumour,
               core = w$value.core, margin = w$value.margin,
               delta = w$value.margin - w$value.core)
  }))
}))
wt <- do.call(rbind, lapply(split(pr, list(pr$contrast, pr$score), drop = TRUE),
  function(d) {
    tt <- suppressWarnings(wilcox.test(d$margin, d$core, paired = TRUE))
    data.frame(contrast = d$contrast[1], score = d$score[1],
               n_tumours = nrow(d), median_delta = median(d$delta),
               n_negative = sum(d$delta < 0), p = tt$p.value)
  }))
wt$p_adj <- ave(wt$p, wt$score, FUN = function(x) p.adjust(x, "BH"))
write.table(pr, file.path(OUT, "ivygap_pairs.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
write.table(wt, file.path(OUT, "ivygap_pairs_test.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
hr("paired core vs margin, three contrasts")
print(wt[wt$score %in% c("PROLIF", "G2M", "INVASION"), ], row.names = FALSE)
cat("\nCompare LE_vs_CT with IT_vs_CT. If they differ, the pooled\n",
    "margin_vs_CT contrast is averaging two distinct comparisons and should\n",
    "not be the headline.\n", sep = "")

write.table(data.frame(key = c("n_perm", "scoring_log2", "scoring_z_primary",
                               "validation_error", "purity_validation_error"),
                       value = c(N_PERM, best$log2, best$zprim, round(best$err, 4),
                                 round(perr, 4))),
            file.path(OUT, "ivygap_params.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
msg("all tables written to ", OUT)
