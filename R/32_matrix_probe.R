# ============================================================
# 32_matrix_probe.R -- what IS the UMIsMatrix?
#
# The header showed values like 2.08163261413574 and 1.04651165008545. Those
# are not UMI counts. Before writing a loader we need to know which of these
# it is, because they call for different handling:
#
#   (a) library-size normalised -- every cell sums to the same total. Then
#       colSums carries NO depth information and nFeature (scale-invariant) is
#       the only usable depth covariate.
#   (b) ambient-corrected counts (SoupX / CellBender) -- non-integer but
#       cell-specific totals. colSums is then a real corrected depth.
#
# Reads the first CHUNK_ROWS gene rows only -- seconds, not minutes.
# ============================================================
R_DIR_BOOT <- Sys.getenv("GOGROW_R", unset = "R")
source(file.path(R_DIR_BOOT, "30_config_sch.R"))
suppressWarnings(suppressMessages(library(data.table)))
hr <- function(x) cat("\n=========== ", x, " ===========\n", sep = "")

CHUNK_ROWS <- as.integer(Sys.getenv("CHUNK_ROWS", unset = "8000"))
d <- fread_gz(F_UMI, nrows = CHUNK_ROWS, showProgress = FALSE)
gid <- as.character(d[[1]]); d[, 1 := NULL]
msg <- function(...) cat(..., "\n", sep = "")
msg("probe block: ", nrow(d), " genes x ", ncol(d), " cells")

hr("are the values integers?")
v <- as.numeric(unlist(d[, 1:200, with = FALSE]))
v <- v[v > 0]
msg("nonzero values sampled: ", length(v))
msg("fraction within 1e-6 of an integer: ",
    round(mean(abs(v - round(v)) < 1e-6), 4))
msg("range: ", paste(signif(range(v), 6), collapse = " to "))

hr("per-cell totals over this block (constant => library-size normalised)")
cs <- colSums(d[, 1:500, with = FALSE])
msg("CV of per-cell block totals: ", round(sd(cs) / mean(cs), 4))
print(summary(as.numeric(cs)))
cat("\nA CV near 0 across a random gene block means every cell was scaled to a\n",
    "common total. A CV of 0.3-1.0 is what real (corrected) counts look like.\n",
    "NOTE: this block is the FIRST ", CHUNK_ROWS, " genes, not a random sample --\n",
    "treat a small CV as suggestive and confirm on the full matrix in step 33.\n", sep = "")

hr("is each cell an integer multiple of its own smallest nonzero value?")
## If X_ij = count_ij * s_j, the smallest nonzero entry in a cell is s_j and
## every other entry is an integer multiple of it. That would let us recover
## true counts -- and with them, real per-cell depth.
res <- lapply(1:8, function(j) {
  x <- as.numeric(d[[j]]); x <- x[x > 0]
  if (length(x) < 20) return(NULL)
  s <- min(x)
  r <- x / s
  data.frame(cell = names(d)[j], n_nonzero = length(x), s_j = signif(s, 6),
             frac_integer_multiple = round(mean(abs(r - round(r)) < 1e-4), 3))
})
print(do.call(rbind, res), row.names = FALSE)
cat("\nfrac_integer_multiple near 1.00 => counts are recoverable as round(X/s_j),\n",
    "which also restores true library size. Well below 1.00 => the matrix was\n",
    "transformed per gene as well, and only nFeature survives as a depth measure.\n",
    sep = "")

hr("gene ids")
msg("n genes in probe: ", length(gid))
msg("examples: ", paste(utils::head(gid, 4), collapse = ", "))
msg("carry version suffixes (ENSG....N)? ", any(grepl("\\.", gid)))
## The 13 mitochondrially-encoded protein genes, by Ensembl id. A
## `^ENSG00000198` prefix match is wrong -- that prefix covers a whole block of
## unrelated genes, so it overcounts badly.
MT_ENS <- c("ENSG00000198888","ENSG00000198763","ENSG00000198804","ENSG00000198712",
            "ENSG00000228253","ENSG00000198899","ENSG00000198938","ENSG00000198840",
            "ENSG00000212907","ENSG00000198886","ENSG00000198786","ENSG00000198695",
            "ENSG00000198727")
msg("MT protein genes in this probe block: ", sum(gid %in% MT_ENS), " of 13")
msg("(the block is only the first ", CHUNK_ROWS, " genes; step 34 checks all)")
