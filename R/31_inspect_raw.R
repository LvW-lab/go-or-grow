# ============================================================
# 31_inspect_raw.R -- discovery only. Reads colData in full and peeks at the
# matrix header. Seconds, no heavy IO, nothing written except a summary.
#
# Run this FIRST.
# ============================================================
R_DIR_BOOT <- Sys.getenv("GOGROW_R", unset = "R")
source(file.path(R_DIR_BOOT, "30_config_sch.R"))
suppressWarnings(suppressMessages(library(data.table)))

hr <- function(x) cat("\n=========== ", x, " ===========\n", sep = "")

## ---- colData -------------------------------------------------
hr("colData")
cd <- fread_gz(F_COLDATA, showProgress = FALSE)
cat("dim: ", nrow(cd), " x ", ncol(cd), "\n", sep = "")
cat("columns:\n"); print(names(cd))
cat("\nhead:\n"); print(utils::head(as.data.frame(cd), 3))

cat("\n-- value counts for every column with <= 30 distinct values --\n")
for (nm in names(cd)) {
  u <- unique(cd[[nm]])
  if (length(u) <= 30) { cat("\n--", nm, "--\n"); print(table(cd[[nm]], useNA = "ifany")) }
}

## ---- sample / patient / location ------------------------------
samp_col <- grep("^sample$", names(cd), ignore.case = TRUE, value = TRUE)[1]
if (!is.na(samp_col)) {
  hr("Sample parsed as <n>_GBM_<patient>_<location>")
  parts <- data.table::tstrsplit(as.character(cd[[samp_col]]), "_", fixed = TRUE)
  cat("tokens per Sample: ", length(parts), "\n", sep = "")
  for (i in seq_along(parts))
    cat(sprintf("  token %d: %d distinct  e.g. %s\n", i,
                length(unique(parts[[i]])),
                paste(utils::head(unique(parts[[i]]), 6), collapse = ", ")))
  if (length(parts) >= 4) {
    cd[, patient := parts[[3]]][, location := tolower(parts[[4]])]
    hr("patient x location -- ALL cells")
    print(table(cd$patient, cd$location))
    cat("\nPatients with center AND periphery are the ones H1 can use.\n")
    ann <- grep("^cellannotation$", names(cd), ignore.case = TRUE, value = TRUE)[1]
    if (!is.na(ann)) {
      hr(paste("annotation x location:", ann))
      print(table(cd[[ann]], cd$location))
      cat("\nThe immune/microglia rows are the inferCNV reference pool.\n",
          "Per-patient CNV needs enough of them in EACH patient -- check the\n",
          "next table before committing to CNV_PER_PATIENT.\n", sep = "")
      hr("candidate reference cells per patient")
      isref <- grepl(CNV_REF_PATTERN, cd[[ann]], ignore.case = TRUE)
      print(table(cd$patient, isref))
    }
  }
}

## ---- UMI matrix header ---------------------------------------
hr("UMIsMatrix header + first rows")
con <- gzfile(F_UMI, "rt")
h <- readLines(con, n = 4); close(con)
f1 <- strsplit(h[1], "\t")[[1]]
cat("header fields: ", length(f1), "\n", sep = "")
cat("first 5 header fields: ", paste(utils::head(f1, 5), collapse = " | "), "\n", sep = "")
for (i in 2:min(4, length(h))) {
  f <- strsplit(h[i], "\t")[[1]]
  cat(sprintf("row %d: id='%s'  nfields=%d  first values: %s\n", i - 1, f[1],
              length(f), paste(f[2:min(6, length(f))], collapse = ", ")))
}
cat("\nGene id type: ENSG... means Ensembl (needs symbol mapping for the gene\n",
    "sets and a matching gene-order file for inferCNV); plain symbols are simpler.\n",
    sep = "")
cat("\ncell ids in colData: ", paste(utils::head(cd[[1]], 3), collapse = " | "), "\n", sep = "")
cat("do matrix columns match colData row ids? ",
    sum(f1 %in% as.character(cd[[1]])), " of ", length(f1), "\n", sep = "")

hr("environment checks")
for (p in c("Seurat", "infercnv", "R.utils", "scDblFinder", "biomaRt",
            "sandwich", "lmtest", "glmmTMB", "metafor", "ggplot2", "jsonlite"))
  cat(sprintf("  %-12s %s\n", p, ifelse(requireNamespace(p, quietly = TRUE),
                                        "installed", "MISSING")))
cat("\ngene order file for inferCNV: ", GENE_ORDER, " -- ",
    ifelse(file.exists(GENE_ORDER), "present", "MISSING"), "\n", sep = "")
cat("\nfile sizes:\n")
for (f in c(F_UMI, F_COLDATA)) cat(sprintf("  %-40s %.1f MB\n", basename(f),
                                           file.size(f) / 1e6))
