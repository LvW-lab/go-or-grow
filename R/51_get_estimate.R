# ============================================================
# 51_get_estimate.R -- obtain the ESTIMATE stromal/immune signatures.
#
# The signatures are NOT a separate download: they ship inside the package as
# inst/extdata/SI_geneset.gmt (141 stromal + 141 immune genes). This script
# installs the package if it can, then extracts that file to a plain TSV so the
# export step never has to depend on the package again -- useful because
# `estimate` lives on R-Forge, which a compute node may not reach.
#
# Run once:  sbatch slurm/51_get_estimate.sh
# ============================================================
source(file.path(Sys.getenv("GOGROW_R", unset = "R"), "paths.R"))
lib <- Sys.getenv("R_LIBS_USER", unset = .libPaths()[1])
dir.create(lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(lib, .libPaths()))
OUT <- file.path(REF_DIR, "estimate_signatures.tsv")
dir.create(dirname(OUT), recursive = TRUE, showWarnings = FALSE)
msg <- function(...) cat(..., "\n", sep = "")

## ---- 1. already installed? -----------------------------------
if (!requireNamespace("estimate", quietly = TRUE)) {
  msg("estimate not installed -- trying sources in order")

  ## (a) R-Forge, the canonical home. Often unreachable from a compute node.
  try(install.packages("estimate", repos = "http://r-forge.r-project.org",
                       lib = lib), silent = TRUE)

  ## (b) GitHub mirror, via remotes.
  if (!requireNamespace("estimate", quietly = TRUE)) {
    if (!requireNamespace("remotes", quietly = TRUE))
      try(install.packages("remotes", lib = lib), silent = TRUE)
    if (requireNamespace("remotes", quietly = TRUE))
      try(remotes::install_github("Moonerss/estimate", lib = lib,
                                  upgrade = "never"), silent = TRUE)
  }
}

## ---- 2. extract the signatures -------------------------------
gmt <- NULL
if (requireNamespace("estimate", quietly = TRUE)) {
  gmt <- system.file("extdata", "SI_geneset.gmt", package = "estimate")
  if (!nzchar(gmt) || !file.exists(gmt)) gmt <- NULL
  msg("estimate installed; SI_geneset.gmt ",
      if (is.null(gmt)) "NOT found inside it" else "found")
}

## Manual fallback: the same file can be copied from any machine that has the
## package, or downloaded from the GitHub mirror's inst/extdata directory.
if (is.null(gmt)) {
  cand <- file.path(REF_DIR, "SI_geneset.gmt")
  hit <- cand[file.exists(cand)]
  if (length(hit)) { gmt <- hit[1]; msg("using a local copy: ", gmt) }
}

if (is.null(gmt)) {
  msg("\nCould not obtain the signatures automatically. Two manual routes:")
  msg("  1. On any machine with the package:")
  msg("       system.file('extdata','SI_geneset.gmt', package='estimate')")
  msg("     then copy that file to ref/SI_geneset.gmt and rerun.")
  msg("  2. Download SI_geneset.gmt from the inst/extdata folder of a GitHub")
  msg("     mirror of the estimate package, same destination.")
  msg("\nThe Ivy GAP export still runs without this -- it simply skips the")
  msg("ESTIMATE-adjusted models and reports only the TUMOUR-score proxy.")
  quit(save = "no", status = 0)
}

## ---- 3. GMT -> TSV -------------------------------------------
## GMT is one gene set per line: name, description, then the genes.
ln <- strsplit(readLines(gmt), "\t")
sets <- setNames(lapply(ln, function(x) toupper(trimws(x[-(1:2)]))),
                 vapply(ln, function(x) x[1], character(1)))
sets <- lapply(sets, function(g) g[nzchar(g)])
msg("\ngene sets in the file:")
print(data.frame(set = names(sets), n_genes = lengths(sets), row.names = NULL))

sname <- grep("stromal", names(sets), ignore.case = TRUE, value = TRUE)[1]
iname <- grep("immune",  names(sets), ignore.case = TRUE, value = TRUE)[1]
if (is.na(sname) || is.na(iname))
  stop("could not identify the stromal and immune sets in ", gmt)

n <- max(length(sets[[sname]]), length(sets[[iname]]))
pad <- function(x) c(x, rep("", n - length(x)))
write.table(data.frame(stromal = pad(sets[[sname]]), immune = pad(sets[[iname]])),
            OUT, sep = "\t", quote = FALSE, row.names = FALSE)
msg("\nwrote ", OUT)
msg("  stromal: ", length(sets[[sname]]), " genes")
msg("  immune : ", length(sets[[iname]]), " genes")
msg("\n50_ivygap_export.R picks this up automatically on its next run.")
