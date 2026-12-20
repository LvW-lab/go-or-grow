# ============================================================
# 10_darmanis_build.R   (schema-specific: gbmseq.org GBM_metadata.csv)
#
# Actual columns in this release:
#   V1 (cell id, unnamed first col), Sample.type, Selection, Location,
#   Sample.name, Total_reads, Unique_reads, Unique_reads_percent,
#   Splice_sites_*, Multimapping_reads_percent, Unmapped_*, ERCC_reads,
#   Non_ERCC_reads, ERCC_to_non_ERCC, Genes_detected, housekeeping_cluster,
#   Cluster_2d, + *_color companions
#
# Two consequences worth knowing before you read any result:
#
#  1. There is NO cell-type column. The published annotation is carried by
#     Cluster_2d. If that holds label strings ("Neoplastic", "Immune cell", ...)
#     we are fine. If it holds cluster NUMBERS, there is no published malignant
#     label at all and step 12's inferCNV becomes the ONLY malignant call --
#     which removes the published-label sensitivity analysis from step 14.
#     The script detects which and says so.
#
#  2. ERCC spike-ins were used. ERCC_to_non_ERCC is an RNA-content measure that
#     does NOT come from the same gene-expression vector as the module scores.
#     That makes it the one depth/content covariate in this whole project that
#     is not circular. Carry it.
# ============================================================

R_DIR_BOOT <- Sys.getenv("GOGROW_R", unset = "R")
source(file.path(R_DIR_BOOT, "00_config_sc.R"))
source(file.path(R_DIR_BOOT, "utils_sc.R"))

suppressWarnings(suppressMessages({
  library(Seurat)
  library(data.table)
}))

INSPECT <- as.integer(Sys.getenv("INSPECT", unset = "1")) == 1

## ---- 1. metadata -------------------------------------------
hr("metadata")
meta <- data.table::fread(F_META, showProgress = FALSE)   # V1 = row-name column
if ("V1" %in% names(meta)) data.table::setnames(meta, "V1", "cell_id")
msg("dim: ", nrow(meta), " rows x ", ncol(meta), " cols")

## ---- 2. explicit mapping -----------------------------------
MAP_CELL    <- "cell_id"
MAP_PATIENT <- "Sample.name"     # BT_S1 / BT_S2 / BT_S4 / BT_S6
MAP_REGION  <- "Location"        # Tumor / Periphery
MAP_TYPE    <- "Cluster_2d"      # published annotation, form TBD -- see below
MAP_SELECT  <- "Selection"
MAP_STYPE   <- "Sample.type"
MAP_HK      <- "housekeeping_cluster"

need <- c(MAP_CELL, MAP_PATIENT, MAP_REGION, MAP_TYPE, MAP_SELECT)
miss <- setdiff(need, names(meta))
if (length(miss))
  stop("missing expected columns: ", paste(miss, collapse = ", "),
       "\nAvailable:\n  ", paste(names(meta), collapse = ", "))

hr("value counts for the annotation columns")
for (nm in c(MAP_STYPE, MAP_SELECT, MAP_REGION, MAP_PATIENT, MAP_TYPE, MAP_HK)) {
  if (!nm %in% names(meta)) next
  u <- unique(meta[[nm]])
  cat("\n--", nm, "-- (", length(u), " distinct)\n", sep = " ")
  if (length(u) <= 30) print(table(meta[[nm]], useNA = "ifany")) else print(utils::head(u, 10))
}

hr("Sample.name x Location -- cells per patient per region")
print(table(meta[[MAP_PATIENT]], meta[[MAP_REGION]]))

hr("Selection x Location -- SELECTION CHECK")
print(table(meta[[MAP_SELECT]], meta[[MAP_REGION]]))
cat("\nIf core and periphery were panned/sorted differently, the cell-type mix\n",
    "differs by construction and so does the malignant subset. That is a\n",
    "harder confound than depth and no covariate fixes it.\n", sep = "")

## ---- 3. is Cluster_2d a label or a number? -----------------
cl <- meta[[MAP_TYPE]]
CLUSTER_IS_LABEL <- is.character(cl) || is.factor(cl)
if (CLUSTER_IS_LABEL && all(grepl("^[0-9.]+$", as.character(cl)))) CLUSTER_IS_LABEL <- FALSE
hr("published annotation form")
if (CLUSTER_IS_LABEL) {
  msg("Cluster_2d holds LABELS -- published cell types available")
  print(table(cl, meta[[MAP_REGION]]))
} else {
  message("Cluster_2d holds cluster NUMBERS, not cell-type names.")
  message("=> CONFIRMED for this release: no cell-type annotation exists in ",
          "GBM_metadata.csv or the GEO_upload xls. Step 12b's chr7/chr10 call ",
          "is the sole malignant definition, and step 14 skips the ",
          "published-label arm. State the CNV threshold in the methods.")
  print(table(cl, meta[[MAP_REGION]]))
}

## ---- 4. technical covariates -------------------------------
hr("technical measures by region (medians)")
tech <- intersect(c("Total_reads", "Unique_reads", "Unique_reads_percent",
                    "Genes_detected", "ERCC_reads", "Non_ERCC_reads",
                    "ERCC_to_non_ERCC", "Multimapping_reads_percent"),
                  names(meta))
print(aggregate(meta[, ..tech], by = list(region = meta[[MAP_REGION]]),
                FUN = function(x) round(stats::median(x, na.rm = TRUE), 4)))
cat("\nERCC_to_non_ERCC is spike-in derived, so it measures RNA content WITHOUT\n",
    "being computed from the same expression vector as the module scores. It\n",
    "is the only non-circular content covariate available anywhere in this\n",
    "project -- if it differs by region, that is a real technical difference\n",
    "rather than the biology-vs-purity ambiguity Ivy GAP got stuck on.\n", sep = "")

## ---- 5. plate: not a column, maybe encoded in the cell id ---
hr("cell id structure -- looking for a plate/batch field")
tok <- strsplit(as.character(meta[[MAP_CELL]]), "[._-]")
ntok <- max(lengths(tok))
msg("cell id example: ", meta[[MAP_CELL]][1], "  (", ntok, " tokens)")
for (i in seq_len(min(ntok, 6))) {
  v <- vapply(tok, function(x) if (length(x) >= i) x[i] else NA_character_, character(1))
  cat(sprintf("  token %d: %d distinct  e.g. %s\n", i, length(unique(v)),
              paste(utils::head(unique(v), 5), collapse = ", ")))
}
cat("\nA token with roughly 10-100 distinct values is probably the plate. If one\n",
    "looks right, set PLATE_TOKEN below; if none does, batch cannot be checked\n",
    "and that limitation goes in the methods.\n", sep = "")
PLATE_TOKEN <- as.integer(Sys.getenv("PLATE_TOKEN", unset = "0"))  # 0 = none

if (INSPECT) {
  cat("\n----------------------------------------------------------\n")
  cat("INSPECT mode -- metadata only, nothing built.\n")
  cat("Confirm: Cluster_2d form, Selection x Location, and the plate token.\n")
  cat("Then rerun with INSPECT=0 (optionally PLATE_TOKEN=n).\n")
  cat("----------------------------------------------------------\n")
  quit(save = "no", status = 0)
}

## ---- 6. counts ---------------------------------------------
hr("raw counts")
msg("reading ", F_RAW, " (~174 MB dense csv; a few minutes)")
cnt <- data.table::fread(F_RAW, showProgress = FALSE)
msg("dim: ", nrow(cnt), " rows x ", ncol(cnt), " cols")
gene_col <- names(cnt)[1]
genes    <- as.character(cnt[[gene_col]])
cnt[, (gene_col) := NULL]
cell_ids <- names(cnt)
cat("first 3 gene ids : ", paste(utils::head(genes, 3), collapse = ", "), "\n", sep = "")
cat("first 3 cell cols: ", paste(utils::head(cell_ids, 3), collapse = ", "), "\n", sep = "")

## HTSeq summary rows and ERCC spike-ins must both leave the expression matrix.
## ERCC in particular would inflate nCount and distort every module score.
JUNK <- c("no_feature", "ambiguous", "alignment_not_unique", "too_low_aQual",
          "not_aligned", "__no_feature", "__ambiguous",
          "__alignment_not_unique", "__too_low_aQual", "__not_aligned")
is_junk <- genes %in% JUNK
is_ercc <- grepl("^ERCC[-_]", genes)
msg("dropping ", sum(is_junk), " HTSeq summary rows and ", sum(is_ercc), " ERCC spike-ins")
drop_rows <- is_junk | is_ercc

## ---- 7. match cells ----------------------------------------
hr("cell matching")
hit <- match_ids(cell_ids, meta[[MAP_CELL]], label = "cells")

## ---- 8. assemble -------------------------------------------
m <- as.matrix(cnt[!drop_rows, ])
rownames(m) <- genes[!drop_rows]
colnames(m) <- cell_ids
rm(cnt); gc()
if (anyDuplicated(rownames(m))) {
  msg("collapsing ", sum(duplicated(rownames(m))), " duplicated gene symbols by sum")
  m <- rowsum(m, rownames(m))
}
m <- Matrix::Matrix(m, sparse = TRUE)

norm_id <- function(x) gsub("[^A-Za-z0-9]", "", toupper(x))
plate <- rep(NA_character_, length(cell_ids))
if (PLATE_TOKEN > 0) {
  tk <- strsplit(as.character(meta[[MAP_CELL]][hit]), "[._-]")
  plate <- vapply(tk, function(x) if (length(x) >= PLATE_TOKEN) x[PLATE_TOKEN] else NA_character_,
                  character(1))
}

cell_meta <- data.frame(
  patient    = as.character(meta[[MAP_PATIENT]][hit]),
  region     = as.character(meta[[MAP_REGION]][hit]),
  type_pub   = as.character(meta[[MAP_TYPE]][hit]),
  selection  = as.character(meta[[MAP_SELECT]][hit]),
  sample_type = if (MAP_STYPE %in% names(meta)) as.character(meta[[MAP_STYPE]][hit]) else NA,
  hk_cluster = if (MAP_HK %in% names(meta)) as.character(meta[[MAP_HK]][hit]) else NA,
  plate      = plate,
  total_reads    = meta[["Total_reads"]][hit],
  uniq_pct       = meta[["Unique_reads_percent"]][hit],
  genes_detected = meta[["Genes_detected"]][hit],
  ercc_ratio     = meta[["ERCC_to_non_ERCC"]][hit],
  row.names = cell_ids, stringsAsFactors = FALSE
)

## Location has THREE levels in this release, not two. Keep the raw label and
## map to an analysis label:
##   core      -- tumour core
##   periphery -- the infiltrating margin; this is what H1 is about
##   distant   -- tissue further out. NOT a third point on the same gradient:
##                treat it as a negative control. If the CNV caller flags a
##                meaningful number of malignant cells out here, the threshold
##                is over-calling and every downstream estimate is inflated.
cell_meta$region_raw <- cell_meta$region
r <- tolower(trimws(cell_meta$region))
cell_meta$region <- ifelse(grepl("periph|margin|infiltr", r), "periphery",
                    ifelse(grepl("tumor|tumour|core",     r), "core",
                    ifelse(grepl("distant|normal|far|control", r), "distant", NA)))
if (anyNA(cell_meta$region)) {
  cat("\nunmapped Location values:\n")
  print(table(cell_meta$region_raw[is.na(cell_meta$region)]))
  stop("unrecognised region labels -- add them to the mapping above rather ",
       "than letting cells fall out silently.")
}
hr("Location mapping")
print(table(raw = cell_meta$region_raw, mapped = cell_meta$region))

srt <- CreateSeuratObject(counts = m, meta.data = cell_meta,
                          project = "darmanis", min.cells = 3, min.features = 0)
## Mitochondrial genes go by several naming conventions depending on the
## annotation vintage. Try each before concluding they are absent.
MT_PATTERNS <- c("^MT-", "^MT\\.", "^mt-", "^MT_",
                 "^(MTND|MTCO|MTATP|MTCYB|MTRNR)[0-9]")
mt_hits <- vapply(MT_PATTERNS, function(p) sum(grepl(p, rownames(srt))), numeric(1))
hr("mitochondrial gene detection")
print(data.frame(pattern = MT_PATTERNS, n_genes = as.integer(mt_hits), row.names = NULL))
mt_pat <- MT_PATTERNS[which.max(mt_hits)]
if (max(mt_hits) > 0) {
  srt[["percent_mt"]] <- PercentageFeatureSet(srt, pattern = mt_pat)
  msg("using pattern '", mt_pat, "' (", max(mt_hits), " genes)")
} else {
  srt[["percent_mt"]] <- 0
  message("No mitochondrial genes under ANY naming convention. Most likely the ",
          "counts were produced against a GTF without chrM, which is common for ",
          "2017-era hg19 pipelines. percent_mt is set to 0 and the QC mito rule ",
          "is inert -- say so in the methods rather than implying a mito filter ",
          "was applied.")
}

## ---- GENE ID COMPATIBILITY -- check here, not at step 13 ----
## The module scores are the whole analysis. If these are Ensembl ids, or an
## older symbol set, AddModuleScore will silently score almost nothing and the
## first sign of trouble would be a meaningless null three steps downstream.
hr("gene set coverage against this matrix")
cov <- data.frame(set = names(GENE_SETS),
                  total = lengths(GENE_SETS),
                  found = vapply(GENE_SETS, function(g) length(intersect(g, rownames(srt))),
                                 numeric(1)),
                  row.names = NULL)
cov$frac <- round(cov$found / cov$total, 2)
print(cov)
msg("row id examples: ", paste(utils::head(rownames(srt), 5), collapse = ", "))
if (cov$frac[cov$set == "PROLIF"] < 0.5) {
  message("Gene identifiers in the counts matrix do not match the gene sets.")
  message("If the row ids look like ENSG..., map them to symbols before ",
          "proceeding. If they look like symbols, the annotation vintage ",
          "differs and the sets need alias resolution.")
  stop("gene set coverage too low to score -- fix identifiers before continuing.")
}
if (any(cov$frac < 0.6))
  message("WARNING: a gene set lost >40% of its members. Scores are not ",
          "comparable to the Ivy GAP values; note which sets in the methods.")

## published malignant label, only if Cluster_2d carries names
if (CLUSTER_IS_LABEL) {
  srt$malignant_pub <- grepl("neoplas|tumou?r|malign", srt$type_pub, ignore.case = TRUE)
  msg("published malignant cells: ", sum(srt$malignant_pub))
  if (sum(srt$malignant_pub) == 0)
    message("WARNING: no Cluster_2d value matched 'neoplastic'. Values: ",
            paste(sort(unique(srt$type_pub)), collapse = " | "))
} else {
  srt$malignant_pub <- NA
  message("no published malignant label -- step 14's published-label arm will skip")
}

## ---- 9. crosstabs ------------------------------------------
hr("patient x region (all cells)")
print(table(srt$patient, srt$region))
if ("distant" %in% srt$region)
  cat("\n'distant' is a negative control, not a third point on the core->margin\n",
      "gradient. H1 is core vs periphery only; distant is where you check\n",
      "whether the malignant caller is over-calling.\n", sep = "")

hr("published annotation x region")
print(table(srt$type_pub, srt$region))

if (CLUSTER_IS_LABEL) {
  hr("PUBLISHED malignant cells by patient x region -- READ THIS FIRST")
  i <- srt$malignant_pub
  print(table(srt$patient[i], srt$region[i]))
  cat("\nIf periphery counts are in the tens for most patients, decide NOW that\n",
      "this arm is descriptive. That call is far harder to make honestly once\n",
      "an effect estimate is on the screen.\n", sep = "")
}

hr("housekeeping_cluster x region -- technical-quality check")
print(table(srt$hk_cluster, srt$region))
cat("\nThis clustering is driven by housekeeping genes, i.e. by technical state.\n",
    "If it separates by region, core and periphery cells differ technically\n",
    "before any biology is considered.\n", sep = "")

if (!all(is.na(srt$plate))) {
  hr("plate x region -- BATCH CHECK")
  pt <- table(srt$plate, srt$region); print(pt)
  msg("fraction of plates seen in only one region: ",
      round(mean(apply(pt, 1, function(x) any(x == 0))), 3))
}

hr("depth by region")
print(aggregate(cbind(nCount_RNA, nFeature_RNA, percent_mt, genes_detected, ercc_ratio) ~ region,
                data = srt@meta.data, FUN = median))
msg("Spearman(nFeature_RNA, genes_detected) = ",
    round(cor(srt$nFeature_RNA, srt$genes_detected, method = "spearman",
              use = "complete.obs"), 3),
    "   (should be ~1; if not, the counts and metadata are misaligned)")

saveRDS(srt, file.path(CACHE, "darmanis_raw.rds"))
msg("saved darmanis_raw.rds  (", ncol(srt), " cells x ", nrow(srt), " genes)")
mem_note()
