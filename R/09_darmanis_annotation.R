# ============================================================
# 09_darmanis_annotation.R
#
# Two files in the release may carry things GBM_metadata.csv does not:
#   GEO_upload/spyros.darmanis_metadata_GBM.xls  -- possibly the cluster ->
#       cell-type key, which GBM_metadata.csv lacks
#   CNVs/normalized_CNV_vectors_per_cell.csv     -- per-cell CNV, i.e. the
#       basis of the published Neoplastic call
#
# Discovery only. Prints structure, writes a key if one is found, changes
# nothing else. Run before 10.
# ============================================================

R_DIR_BOOT <- Sys.getenv("GOGROW_R", unset = "R")
source(file.path(R_DIR_BOOT, "00_config_sc.R"))
source(file.path(R_DIR_BOOT, "utils_sc.R"))
suppressWarnings(suppressMessages(library(data.table)))

## ---- 1. the xls ---------------------------------------------
hr("GEO_upload metadata")
xls <- list.files(file.path(DATA_DIR, "GEO_upload"), pattern = "\\.xlsx?$",
                  full.names = TRUE)
if (!length(xls)) {
  msg("no xls found under GEO_upload/")
} else if (!requireNamespace("readxl", quietly = TRUE)) {
  message("readxl not installed. Either:")
  message("  Rscript -e 'install.packages(\"readxl\")'")
  message("  or convert once:  libreoffice --headless --convert-to csv ", xls[1])
} else {
  for (f in xls) {
    sh <- readxl::excel_sheets(f)
    msg(basename(f), " sheets: ", paste(sh, collapse = ", "))
    for (s in sh) {
      d <- readxl::read_excel(f, sheet = s, n_max = 5000)
      cat("\n-- sheet '", s, "': ", nrow(d), " x ", ncol(d), "\n", sep = "")
      print(names(d))
      print(utils::head(as.data.frame(d), 3))
      ## any column with 5-15 distinct character values is a candidate
      ## cell-type key -- exactly what GBM_metadata.csv is missing
      for (nm in names(d)) {
        u <- unique(d[[nm]])
        if (is.character(d[[nm]]) && length(u) >= 4 && length(u) <= 20) {
          cat("\n  candidate annotation column '", nm, "':\n", sep = "")
          print(table(d[[nm]], useNA = "ifany"))
        }
      }
    }
  }
}

## ---- 2. the published per-cell CNV --------------------------
hr("CNVs/ per-cell vectors")
f_cnv <- file.path(DATA_DIR, "CNVs", "normalized_CNV_vectors_per_cell.csv")
f_brk <- file.path(DATA_DIR, "CNVs",
                   "normalized_CNV_vectors_per_cell_chromosome_breakpoints.csv")
for (f in c(f_cnv, f_brk)) {
  if (!file.exists(f)) { msg("missing: ", basename(f)); next }
  msg(basename(f), "  ", round(file.size(f) / 1e6, 1), " MB")
  hdr <- data.table::fread(f, nrows = 3, showProgress = FALSE)
  cat("  ", nrow(hdr), " rows read, ", ncol(hdr), " cols\n", sep = "")
  cat("  first 8 col names: ", paste(utils::head(names(hdr), 8), collapse = ", "), "\n", sep = "")
  cat("  first col values : ", paste(utils::head(hdr[[1]], 3), collapse = ", "), "\n", sep = "")
  cat("  value range in row 1: ",
      paste(range(suppressWarnings(as.numeric(unlist(hdr[1, -1, with = FALSE]))),
                  na.rm = TRUE), collapse = " to "), "\n", sep = "")
}
cat("\nWhat to look for: whether rows are cells or genomic bins, and whether the\n",
    "neutral value is 0 or 1. 12b needs both. If the breakpoints file carries\n",
    "chromosome labels, that is the one to use -- see 12b.\n", sep = "")
mem_note()
