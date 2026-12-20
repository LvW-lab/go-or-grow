# ============================================================
# 33_gene_order.R -- build the inferCNV gene-order file, keyed on Ensembl.
#
# inferCNV needs chromosome + start + end for every gene, in genomic order, and
# the keys must match the matrix rownames exactly. The matrix is Ensembl, so a
# symbol-keyed gencode file would silently drop most genes and hand inferCNV a
# scrambled genome -- which produces a CNV heatmap that looks plausible and
# means nothing.
#
# Also writes the Ensembl -> symbol map the gene sets need for scoring.
# ============================================================
R_DIR_BOOT <- Sys.getenv("GOGROW_R", unset = "R")
source(file.path(R_DIR_BOOT, "30_config_sch.R"))
suppressWarnings(suppressMessages(library(data.table)))

## gene ids only -- cut avoids parsing 45k columns
genes <- fread_gz(paste0(F_UMI), select = 1, showProgress = FALSE)[[1]]
genes <- as.character(genes)
genes_nov <- sub("\\..*$", "", genes)   # drop version suffix if present
cat("genes in matrix: ", length(genes), "\n", sep = "")

dir.create(dirname(GENE_ORDER), recursive = TRUE, showWarnings = FALSE)
MAP_OUT <- file.path(dirname(GENE_ORDER), "ensembl_to_symbol.tsv")

## Three routes, best first. EnsDb is offline and authoritative for Ensembl
## ids; biomaRt needs outbound https to ensembl.org, which a compute node may
## not have; a local GTF is the manual fallback.
bm <- NULL

if (requireNamespace("EnsDb.Hsapiens.v86", quietly = TRUE) &&
    requireNamespace("ensembldb", quietly = TRUE)) {
  cat("using EnsDb.Hsapiens.v86 (offline)\n")
  edb <- EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86
  g <- ensembldb::genes(edb, columns = c("gene_id", "gene_name", "seq_name",
                                         "gene_seq_start", "gene_seq_end"),
                        return.type = "data.frame")
  bm <- data.frame(ensembl_gene_id = g$gene_id,
                   hgnc_symbol     = g$gene_name,
                   chromosome_name = as.character(g$seq_name),
                   start_position  = g$gene_seq_start,
                   end_position    = g$gene_seq_end,
                   stringsAsFactors = FALSE)
  cat("EnsDb returned ", nrow(bm), " genes\n", sep = "")

} else if (requireNamespace("biomaRt", quietly = TRUE)) {
  library(biomaRt)
  cat("querying Ensembl via biomaRt (needs outbound https to ensembl.org)\n")
  mart <- tryCatch(useEnsembl("genes", dataset = "hsapiens_gene_ensembl"),
                   error = function(e) {
                     message("useEnsembl failed: ", conditionMessage(e))
                     tryCatch(useEnsembl("genes", dataset = "hsapiens_gene_ensembl",
                                         mirror = "useast"),
                              error = function(e2) NULL)
                   })
  if (is.null(mart))
    stop("biomaRt could not reach Ensembl. Install EnsDb.Hsapiens.v86 instead ",
         "(R/install_packages.R), or place a GENCODE GTF in ", dirname(GENE_ORDER))
  bm <- getBM(attributes = c("ensembl_gene_id", "hgnc_symbol", "chromosome_name",
                             "start_position", "end_position"),
              filters = "ensembl_gene_id", values = unique(genes_nov), mart = mart)
  cat("biomaRt returned ", nrow(bm), " rows\n", sep = "")

} else {
  gtfs <- list.files(dirname(GENE_ORDER), pattern = "\\.gtf(\\.gz)?$", full.names = TRUE)
  if (!length(gtfs))
    stop("no gene annotation available. Run R/install_packages.R to get ",
         "EnsDb.Hsapiens.v86, or place a GENCODE GTF in ", dirname(GENE_ORDER))
  cat("parsing GTF: ", gtfs[1], "\n", sep = "")
  g <- fread_gz(gtfs[1], sep = "\t", header = FALSE, showProgress = FALSE)
  g <- g[V3 == "gene"]
  bm <- data.frame(
    ensembl_gene_id = sub('.*gene_id "([^".]+).*', "\\1", g$V9),
    hgnc_symbol     = sub('.*gene_name "([^"]+)".*', "\\1", g$V9),
    chromosome_name = sub("^chr", "", g$V1),
    start_position  = g$V4, end_position = g$V5,
    stringsAsFactors = FALSE)
}

CHRS <- c(as.character(1:22), "X", "Y")
bm <- bm[bm$chromosome_name %in% CHRS, ]
bm <- bm[!duplicated(bm$ensembl_gene_id), ]
bm$chr_n <- match(bm$chromosome_name, CHRS)
bm <- bm[order(bm$chr_n, bm$start_position), ]

keep <- bm$ensembl_gene_id %in% genes_nov
bm <- bm[keep, ]
cat("genes with positions on chr1-22/X/Y: ", nrow(bm), " (",
    round(100 * nrow(bm) / length(unique(genes_nov)), 1), "% of the matrix)\n", sep = "")
if (nrow(bm) < 0.5 * length(unique(genes_nov)))
  stop("fewer than half the matrix genes got positions -- the id types do not ",
       "match. Do not run inferCNV on this; it would scramble the genome.")

go <- data.frame(gene = bm$ensembl_gene_id,
                 chr  = paste0("chr", bm$chromosome_name),
                 start = bm$start_position, end = bm$end_position)
write.table(go, GENE_ORDER, sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = FALSE)
cat("wrote ", GENE_ORDER, "\n", sep = "")
print(table(go$chr)[paste0("chr", CHRS)])

map <- data.frame(ensembl = bm$ensembl_gene_id, symbol = toupper(bm$hgnc_symbol))
map <- map[nzchar(map$symbol) & !is.na(map$symbol), ]
write.table(map, MAP_OUT, sep = "\t", quote = FALSE, row.names = FALSE)
cat("wrote ", MAP_OUT, " (", nrow(map), " mapped symbols)\n", sep = "")

cov <- sapply(GENE_SETS, function(g) sum(g %in% map$symbol))
cat("\ngene set coverage after mapping:\n")
print(data.frame(set = names(GENE_SETS), total = lengths(GENE_SETS),
                 found = as.integer(cov), row.names = NULL))
if (cov[["PROLIF"]] < 0.8 * length(GENE_SETS$PROLIF))
  message("WARNING: PROLIF coverage is low. Some symbols may be aliases; ",
          "consider adding an alias lookup before scoring.")
