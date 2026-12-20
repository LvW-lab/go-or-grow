# ============================================================
# utils_sc.R -- helpers shared across the Darmanis scripts
# ============================================================

msg <- function(...) {
  cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")
  flush.console()
}

hr <- function(title = "") {
  cat("\n=========== ", title, " ===========\n", sep = "")
}

## Cache one step at a time. A wall-clock timeout should cost one step,
## not the whole run.
cached <- function(key, expr, force = FALSE) {
  f <- file.path(CACHE, paste0(key, ".rds"))
  if (!force && file.exists(f)) {
    msg("cache hit: ", key)
    return(readRDS(f))
  }
  t0 <- Sys.time()
  val <- force(expr)
  saveRDS(val, f)
  msg("cached ", key, " in ", round(difftime(Sys.time(), t0, units = "mins"), 2), " min")
  val
}

## Save results BEFORE plotting. A ggplot error once discarded a whole analysis.
save_table <- function(x, name) {
  f <- file.path(TAB_DIR, paste0(name, ".tsv"))
  utils::write.table(x, f, sep = "\t", quote = FALSE, row.names = FALSE)
  msg("wrote ", f)
  invisible(f)
}

## Adaptive outlier rule on the log scale.
mad_outlier <- function(x, nmads = QC_MAD_N, log = TRUE, side = c("both", "lower", "upper")) {
  side <- match.arg(side)
  v <- if (log) log10(x + 1) else x
  m <- stats::median(v, na.rm = TRUE)
  s <- stats::mad(v, na.rm = TRUE)
  if (!is.finite(s) || s == 0) return(rep(FALSE, length(v)))
  lo <- v < m - nmads * s
  hi <- v > m + nmads * s
  switch(side, both = lo | hi, lower = lo, upper = hi)
}

## Wilson interval -- proportions here are often small (few periphery
## malignant cells), and Wald intervals lie in that regime.
wilson_ci <- function(k, n, conf = 0.95) {
  if (n == 0) return(c(est = NA_real_, lo = NA_real_, hi = NA_real_))
  z <- stats::qnorm(1 - (1 - conf) / 2)
  p <- k / n
  d <- 1 + z^2 / n
  c(est = p,
    lo  = ((p + z^2 / (2 * n)) - z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / d,
    hi  = ((p + z^2 / (2 * n)) + z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / d)
}

## ------------------------------------------------------------
## COMPOSITIONAL NULL
##
## Both module scores come from one expression vector of fixed total, so a
## negative score-score correlation arises with zero biology -- and it points
## exactly the direction go-or-grow predicts. The null: replace the query set
## with random genes matched on mean-expression bin, recompute the score, and
## recompute the correlation. The observed value has to beat THAT, not zero.
## ------------------------------------------------------------
build_expr_bins <- function(mat, n_bins = 25) {
  ## Precompute ONCE. The earlier version recomputed rowMeans() inside every
  ## permutation -- 2000 passes over a 15k x 3.5k sparse matrix, which turns a
  ## two-minute null into an overnight job.
  mu <- Matrix::rowMeans(mat)
  mu <- mu[is.finite(mu)]
  br <- stats::quantile(mu, probs = seq(0, 1, length.out = n_bins + 1), na.rm = TRUE)
  br[1] <- -Inf; br[length(br)] <- Inf
  bin <- cut(mu, breaks = br, labels = FALSE, include.lowest = TRUE)
  names(bin) <- names(mu)
  list(mu = mu, bin = bin, bins = split(names(mu), bin))
}

## B is the object returned by build_expr_bins().
match_random_set <- function(query_genes, B) {
  qb <- B$bin[intersect(query_genes, names(B$bin))]
  qb <- qb[!is.na(qb)]
  if (!length(qb)) return(character(0))
  out <- character(0)
  for (b in unique(qb)) {
    k    <- sum(qb == b)
    pool <- setdiff(B$bins[[as.character(b)]], query_genes)
    if (length(pool) < k) pool <- setdiff(names(B$bin), query_genes)
    if (!length(pool)) next
    out <- c(out, sample(pool, min(k, length(pool))))
  }
  out
}

## score_fun(genes) -> numeric vector over cells; fixed_score stays fixed.
compositional_null_cor <- function(query_genes, fixed_score, score_fun, B,
                                   n_perm = N_PERM_COMP, method = "spearman") {
  obs <- suppressWarnings(stats::cor(score_fun(query_genes), fixed_score,
                                     method = method, use = "complete.obs"))
  t0 <- Sys.time()
  null <- vapply(seq_len(n_perm), function(i) {
    g <- match_random_set(query_genes, B)
    if (!length(g)) return(NA_real_)
    suppressWarnings(stats::cor(score_fun(g), fixed_score,
                                method = method, use = "complete.obs"))
  }, numeric(1))
  msg("  ", n_perm, " null draws in ",
      round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2), " min")
  null <- null[is.finite(null)]
  if (!length(null)) stop("all null draws failed -- check the gene set overlaps the matrix")
  ## one-sided: is the observed correlation MORE negative than the null?
  p_emp <- (sum(null <= obs) + 1) / (length(null) + 1)
  list(observed  = obs,
       null_mean = mean(null),
       null_sd   = stats::sd(null),
       null_q025 = unname(stats::quantile(null, 0.025)),
       null_q975 = unname(stats::quantile(null, 0.975)),
       z         = (obs - mean(null)) / stats::sd(null),
       p_emp     = p_emp,
       n_null    = length(null),
       null_draws = null)
}

## ------------------------------------------------------------
## Cell-id matching across files.
##
## R's write.csv puts an "X" in front of column names that start with a digit,
## so a counts header can read "X1001000271.D1" while the metadata says
## "1001000271.D1". Matching those naively gives zero hits. Try the plausible
## normalisations, report the match rate of each, and use the best.
## ------------------------------------------------------------
match_ids <- function(query, target, label = "cells", min_frac = 1) {
  base   <- function(x) gsub("[^A-Za-z0-9]", "", toupper(x))
  stripX <- function(x) sub("^X", "", x)
  variants <- list(
    "as-is"             = list(q = base,                        t = base),
    "strip X on query"  = list(q = function(x) stripX(base(x)), t = base),
    "strip X on target" = list(q = base,                        t = function(x) stripX(base(x))),
    "strip X on both"   = list(q = function(x) stripX(base(x)), t = function(x) stripX(base(x)))
  )
  best <- NULL
  for (nm in names(variants)) {
    v <- variants[[nm]]
    h <- match(v$q(query), v$t(target))
    n <- sum(!is.na(h))
    msg("  id matching '", nm, "': ", n, " / ", length(query))
    if (is.null(best) || n > best$n) best <- list(name = nm, hit = h, n = n)
    if (n == length(query)) break
  }
  msg("  using '", best$name, "' (", best$n, " / ", length(query), " ", label, ")")
  if (best$n < min_frac * length(query)) {
    cat("\nunmatched query ids (first 10):\n")
    print(utils::head(query[is.na(best$hit)], 10))
    cat("\ntarget ids (first 10):\n")
    print(utils::head(target, 10))
    stop(length(query) - best$n, " of ", length(query), " ", label,
         " could not be matched. A partial mapping silently drops cells; if the ",
         "dropped cells are region-biased the analysis is dead.")
  }
  best$hit
}

## Report peak memory from inside R (Linux: reads /proc/self/status).
mem_note <- function() {
  msg("peak RSS so far: ",
      round(as.numeric(gsub("[^0-9]", "", system("grep VmHWM /proc/self/status",
                                                 intern = TRUE))) / 1024 / 1024, 2), " GB")
}
