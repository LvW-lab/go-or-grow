## =====================================================================
## ivygap_download.R -- fetch Ivy GAP RNA-seq + annotations, build a
## tidy sample table and expression matrix ready for the go/grow test.
##
##   Rscript R/ivygap_download.R      (from the repository root)
##
## Downloads ~90 MB. Everything lands in data/ivygap/.
## =====================================================================

source(file.path(Sys.getenv("GOGROW_R", unset = "R"), "paths.R"))
IVY_DIR <- file.path(DATA_ROOT, "ivygap")
dir.create(IVY_DIR, recursive = TRUE, showWarnings = FALSE)
options(timeout = 1800)
suppressPackageStartupMessages(library(dplyr))

## ---------------------------------------------------------------------
## 1. The RNA-seq matrix (FPKM) + row/column annotations
## ---------------------------------------------------------------------
## Single zip containing fpkm_table.csv, columns-samples.csv,
## rows-genes.csv and README.txt.
zip_path <- file.path(IVY_DIR, "gene_expression_matrix_2014-11-25.zip")
url_fpkm <- "http://api.brain-map.org/api/v2/well_known_file_download/305873915"

if (!file.exists(zip_path)) {
  message("downloading expression matrix (~88 MB)...")
  download.file(url_fpkm, zip_path, mode = "wb")
}
## If this 404s, the well_known_file id has changed -- get the current link
## from https://glioblastoma.alleninstitute.org/static/download.html
if (file.size(zip_path) < 1e6) stop("download looks truncated; check the URL")

unzip(zip_path, exdir = IVY_DIR, overwrite = FALSE)
print(list.files(IVY_DIR))

## ---------------------------------------------------------------------
## 2. Read and assemble
## ---------------------------------------------------------------------
fpkm <- read.csv(file.path(IVY_DIR, "fpkm_table.csv"),
                 check.names = FALSE, stringsAsFactors = FALSE)
genes <- read.csv(file.path(IVY_DIR, "rows-genes.csv"), stringsAsFactors = FALSE)
samp  <- read.csv(file.path(IVY_DIR, "columns-samples.csv"), stringsAsFactors = FALSE)

mat <- data.matrix(fpkm[, -1])           # col 1 is gene_id
rownames(mat) <- genes$gene_symbol[match(fpkm[[1]], genes$gene_id)]
stopifnot(identical(as.character(colnames(mat)), as.character(samp$rna_well_id)))

cat("\nexpression matrix: ", nrow(mat), " genes x ", ncol(mat), " samples\n", sep = "")

## ---------------------------------------------------------------------
## 3. The structure annotation -- this is the whole reason to use Ivy GAP
## ---------------------------------------------------------------------
cat("\ncolumns available in columns-samples.csv:\n")
print(names(samp))

## The column carrying the neuropathologist call is not consistently named
## across releases of this file, so find it by CONTENT rather than by name:
## the right column is the one whose values are drawn from the known
## structure acronym vocabulary.
IVY_ACRONYMS <- c("LE","LEhbv","IT","IThbv","CT","CTpan","CTpnz","CTpnn",
                  "CTmvp","CThbv","CTne")
score_col <- sapply(samp, function(v) {
  v <- as.character(v)
  if (all(is.na(v))) return(0)
  mean(v %in% IVY_ACRONYMS, na.rm = TRUE)
})
struct_col <- names(which.max(score_col))

if (max(score_col) > 0.8) {
  message("structure column detected: ", struct_col)
  samp$structure_acronym <- as.character(samp[[struct_col]])
} else {
  ## Fall back to a full structure NAME column and map it down to acronyms.
  name_col <- grep("structure.*name|feature", names(samp), value = TRUE,
                   ignore.case = TRUE)[1]
  if (is.na(name_col))
    stop("cannot find the structure annotation column. Inspect names(samp) ",
         "above and set struct_col manually.")
  message("no acronym column; deriving from '", name_col, "'")
  nm <- tolower(as.character(samp[[name_col]]))
  samp$structure_acronym <- dplyr::case_when(
    grepl("pseudopalisading.*around necrosis", nm)      ~ "CTpan",
    grepl("pseudopalisading.*no.*necrosis", nm)         ~ "CTpnn",
    grepl("perinecrotic", nm)                           ~ "CTpnz",
    grepl("^necrosis|\\bnecrosis\\b", nm)               ~ "CTne",
    grepl("microvascular", nm)                          ~ "CTmvp",
    grepl("hyperplastic.*leading", nm)                  ~ "LEhbv",
    grepl("hyperplastic.*infiltrating", nm)             ~ "IThbv",
    grepl("hyperplastic", nm)                           ~ "CThbv",
    grepl("leading edge", nm)                           ~ "LE",
    grepl("infiltrating", nm)                           ~ "IT",
    grepl("cellular tumor|cellular tumour", nm)         ~ "CT",
    TRUE                                                ~ NA_character_)
  if (mean(is.na(samp$structure_acronym)) > 0.5)
    stop("structure mapping failed; unique values were:\n",
         paste(unique(nm)[1:min(20, length(unique(nm)))], collapse = "\n"))
}

## structure_acronym encodes the neuropathologist call per LCM sample:
##   LE     leading edge                 (tumour margin)
##   IT     infiltrating tumour          (between margin and core)
##   CT     cellular tumour              (core proper)
##   CTpan  pseudopalisading cells around necrosis   <- NECROSIS
##   CTpnz  perinecrotic zone                        <- NECROSIS
##   CTne   necrosis                                 <- NECROSIS
##   CTpnn / CTmvp / CThbv / LEhbv / IThbv -- other core sub-features
cat("\nsamples per structure:\n")
print(sort(table(samp$structure_acronym), decreasing = TRUE))
tumor_col <- grep("^tumor_id$|^tumour_id$|^tumor_name$|donor", names(samp),
                  value = TRUE, ignore.case = TRUE)[1]
if (is.na(tumor_col)) tumor_col <- grep("tumor", names(samp), value = TRUE,
                                        ignore.case = TRUE)[1]
samp$tumor_id <- samp[[tumor_col]]
cat("\ntumours (blocks):", length(unique(samp$tumor_id)),
    sprintf("  [from column '%s']", tumor_col), "\n")
cat("samples per tumour: ",
    paste(range(table(samp$tumor_id)), collapse = "-"), "\n")

## The comparison the go/grow question needs, with necrosis EXCLUDED from core
NECROTIC   <- c("CTpan", "CTpnz", "CTne")
CORE_CLEAN <- c("CT")
MARGIN     <- c("LE", "IT")

samp$region <- with(samp, ifelse(structure_acronym %in% CORE_CLEAN, "core",
                          ifelse(structure_acronym %in% MARGIN, "margin",
                          ifelse(structure_acronym %in% NECROTIC, "necrotic",
                                 "other"))))
cat("\nregion assignment:\n"); print(table(samp$region))

saveRDS(list(fpkm = mat, samples = samp, genes = genes),
        file.path(IVY_DIR, "ivygap.rds"))
cat("\nsaved:", file.path(IVY_DIR, "ivygap.rds"), "\n")

## ---------------------------------------------------------------------
## 4. Caveats to carry forward
## ---------------------------------------------------------------------
cat("
NOTE ON THE DATA
 * FPKM from a 2014 pipeline, gene SYMBOLS not Ensembl IDs. Fine for gene-set
   scoring (ssGSEA / singscore on log2(FPKM+1)); do NOT run DESeq2 on it --
   these are not counts.
 * Duplicate symbols exist. Collapse by max mean expression before scoring.
 * Samples are LCM bulk, so LE and IT are heavily diluted with normal brain.
   That is expected and is exactly why Ivy GAP is the necrosis-stratification
   arm, not the primary per-cell test.
 * Unit of replication is the TUMOUR, not the sample. Several sub-blocks come
   from the same tumour -- use a random effect for tumor_id.
 * Raw reads are at GEO GSE107559 if you ever need to requantify; SNP array
   data is GSE107558. Histology images are on TCIA. The clinical/genomic
   database at ivygap.org needs separate registration.
")
