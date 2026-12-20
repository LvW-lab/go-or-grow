# ============================================================
# 39_h2.R -- H2: within a malignant cell, are migration and proliferation
# mutually exclusive? The actual go-or-grow hypothesis.
#
# Ivy GAP gave Spearman(INVASION, PROLIF) = -0.449 across 30 bulk samples. That
# number was never usable: both scores come from one expression vector of fixed
# total, so a negative correlation arises with zero biology and points exactly
# the direction the hypothesis predicts. Here it is testable against an
# expression-matched null, in single cells, within patient and within state.
# ============================================================
R_DIR_BOOT <- Sys.getenv("GOGROW_R", unset = "R")
source(file.path(R_DIR_BOOT, "30_config_sch.R"))
suppressWarnings(suppressMessages({ library(Seurat); library(Matrix); library(data.table) }))
msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")
hr <- function(x) cat("\n=========== ", x, " ===========\n", sep = "")

srt <- readRDS(file.path(CACHE, "sch_scored.rds"))
srt <- subset(srt, cells = colnames(srt)[srt$malignant & srt$region %in% REGIONS])
msg("malignant cells: ", ncol(srt))

map <- fread(file.path(dirname(GENE_ORDER), "ensembl_to_symbol.tsv"))
sym <- map$symbol[match(rownames(srt), map$ensembl)]
keep <- !is.na(sym) & nzchar(sym)
X <- GetAssayData(srt, layer = "data")[keep, ]
rownames(X) <- make.unique(sym[keep])
X <- X[Matrix::rowSums(X > 0) >= 10, ]
msg("genes for scoring: ", nrow(X))

## expression-matched bins, computed ONCE (recomputing inside the permutation
## loop turns a two-minute null into an overnight job)
mu <- Matrix::rowMeans(X)
br <- quantile(mu, seq(0, 1, length.out = 26)); br[1] <- -Inf; br[26] <- Inf
bin <- cut(mu, br, labels = FALSE, include.lowest = TRUE); names(bin) <- rownames(X)
bins <- split(names(bin), bin)

matched <- function(q) {
  qb <- bin[intersect(q, names(bin))]; qb <- qb[!is.na(qb)]
  out <- character(0)
  for (b in unique(qb)) {
    k <- sum(qb == b); pool <- setdiff(bins[[as.character(b)]], q)
    if (length(pool) < k) pool <- setdiff(names(bin), q)
    if (length(pool)) out <- c(out, sample(pool, min(k, length(pool))))
  }
  out
}
score <- function(g) {
  g <- intersect(g, rownames(X)); if (!length(g)) return(rep(NA_real_, ncol(X)))
  ctrl <- matched(g); if (!length(ctrl)) return(rep(NA_real_, ncol(X)))
  as.numeric(Matrix::colMeans(X[g, , drop = FALSE]) -
             Matrix::colMeans(X[ctrl, , drop = FALSE]))
}

inv <- intersect(GENE_SETS$INVASION, rownames(X))
msg("INVASION genes present: ", length(inv), " of ", length(GENE_SETS$INVASION))

for (targ in c("PROLIF", "cc_max")) {
  hr(paste0("H2 vs ", targ, " -- observed against the compositional null"))
  fixed <- srt@meta.data[[targ]]
  obs <- cor(score(inv), fixed, method = "spearman", use = "complete.obs")
  t0 <- Sys.time()
  null <- replicate(N_PERM_COMP,
    cor(score(matched(inv)), fixed, method = "spearman", use = "complete.obs"))
  null <- null[is.finite(null)]
  msg(length(null), " null draws in ",
      round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2), " min")
  print(data.frame(observed = round(obs, 4), null_mean = round(mean(null), 4),
                   null_sd = round(sd(null), 4),
                   null_lo = round(quantile(null, .025), 4),
                   null_hi = round(quantile(null, .975), 4),
                   z = round((obs - mean(null)) / sd(null), 3),
                   p_emp = signif((sum(null <= obs) + 1) / (length(null) + 1), 3),
                   row.names = NULL))
  saveRDS(list(observed = obs, null = null),
          file.path(CACHE, paste0("h2_null_", targ, ".rds")))
  cat("\nInside the null band means a -0.4-style correlation is an artefact of\n",
      "scoring two modules off one library and carries no evidence for H2.\n",
      "Showing that cleanly invalidates a common analysis pattern, not just\n",
      "this one number -- a result either way.\n", sep = "")
}

hr("within patient (a pooled correlation can be entirely between-patient)")
md <- srt@meta.data
print(do.call(rbind, lapply(sort(unique(md$patient)), function(p) {
  g <- md[md$patient == p, ]; if (nrow(g) < 30) return(NULL)
  data.frame(patient = p, n = nrow(g),
             rho_PROLIF = round(cor(g$INVASION, g$PROLIF, method = "spearman"), 3),
             rho_ccmax  = round(cor(g$INVASION, g$cc_max, method = "spearman"), 3))
})), row.names = FALSE)

for (sc in intersect(c("neftel_state", "CellAnnotationFine"), colnames(md))) {
  hr(paste0("within state (", sc, ")"))
  print(do.call(rbind, lapply(sort(unique(md[[sc]])), function(s) {
    g <- md[md[[sc]] == s, ]; if (nrow(g) < 30) return(NULL)
    data.frame(state = s, n = nrow(g),
               rho = round(cor(g$INVASION, g$cc_max, method = "spearman"), 3))
  })), row.names = FALSE)
  cat("\nA correlation present only ACROSS states means invasive-leaning states\n",
      "are less proliferative -- a state-level fact. Go-or-grow as usually\n",
      "stated is a within-cell trade-off, so it must hold WITHIN state too.\n", sep = "")
}

hr("joint model: cycling ~ invasion + region + depth, clustered on patient")
suppressMessages({ library(sandwich); library(lmtest) })
md$cyc <- as.integer(as.character(md$phase) %in% c("S", "G2M"))
m <- glm(cyc ~ INVASION + region + patient + log_depth, data = md, family = binomial())
ct <- lmtest::coeftest(m, vcov. = sandwich::vcovCL(m, cluster = md$patient))
print(round(ct[grep("^INVASION|^region", rownames(ct)), , drop = FALSE], 4))
cat("\nThe INVASION coefficient is H2 with region held constant; the region\n",
    "coefficient is H1 with invasion held constant. Both from one model is the\n",
    "separation this project is built on -- but both scores still come from the\n",
    "same library, so the compositional null above governs the reading.\n", sep = "")

hr("is INVASION a purity proxy in disguise?")
for (o in intersect(c("NEURONAL", "OLIGO", "TUMOUR", "HYPOXIA"), colnames(md)))
  msg("Spearman(INVASION, ", o, ") = ",
      round(cor(md$INVASION, md[[o]], method = "spearman"), 3))
msg("Spearman(INVASION, cnv_gbm) = ",
    round(cor(md$INVASION, md$cnv_gbm, method = "spearman", use = "complete.obs"), 3))
cat("\nIvy GAP's apparent signal turned out to be tumour content. If INVASION\n",
    "tracks NEURONAL or OLIGO here, it is reading ambient or neighbouring\n",
    "normal brain and the same trap has been re-entered one level down.\n", sep = "")
