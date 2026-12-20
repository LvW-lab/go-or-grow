# One-shot install of the packages the single-cell arms need beyond the core
# stack (Seurat, infercnv, metafor, data.table, ggplot2, dplyr, tidyr).
# Run once, interactively or via slurm/32_install.sh.
#
# R.utils is only needed for fread() on .gz -- the pipeline uses a zcat fallback,
# so this is convenience rather than a requirement.
lib <- Sys.getenv("R_LIBS_USER", unset = .libPaths()[1])
dir.create(lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(lib, .libPaths()))

cran <- c("R.utils",    # fread on .gz
          "sandwich",   # cluster-robust SEs
          "lmtest",     # coeftest against those SEs
          "jsonlite")   # gene-set export shared with the Python arm
# EnsDb.Hsapiens.v86 is the important one: Ensembl gene IDs with chromosome,
# start, end AND symbol, entirely offline. It replaces a biomaRt round-trip to
# ensembl.org, which may not be reachable from a compute node -- and a gene
# order file is a hard prerequisite for inferCNV.
bioc <- c("scDblFinder", "EnsDb.Hsapiens.v86", "ensembldb", "biomaRt")

for (p in cran) {
  if (!requireNamespace(p, quietly = TRUE)) {
    message("installing ", p)
    install.packages(p, lib = lib)
  } else message(p, " already present")
}

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", lib = lib)
for (p in bioc) {
  if (!requireNamespace(p, quietly = TRUE)) {
    message("installing (Bioc) ", p)
    try(BiocManager::install(p, lib = lib, ask = FALSE, update = FALSE), silent = TRUE)
  } else message(p, " already present")
}

## glmmTMB is optional -- only for a random-intercept GLMM sensitivity check.
## With ~8 patients, fixed effects plus clustered SEs are the defensible primary
## analysis anyway, so do not block the pipeline on this one.
if (!requireNamespace("glmmTMB", quietly = TRUE))
  try(install.packages("glmmTMB", lib = lib), silent = TRUE)

cat("\n--- final state ---\n")
for (p in c(cran, bioc, "glmmTMB", "Seurat", "infercnv", "metafor"))
  cat(sprintf("  %-14s %s\n", p,
              ifelse(requireNamespace(p, quietly = TRUE), "OK", "MISSING")))
