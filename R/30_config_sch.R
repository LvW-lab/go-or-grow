# ============================================================
# 30_config_sch.R -- Schmassmann / eLife GSE197543, rebuilt in R from raw
#
# Rebuilt from GSE197543_UMIsMatrix.txt.gz + GSE197543_colData.txt.gz rather
# than the notebook's h5ad, because the malignant call is the load-bearing step
# and it was previously made by picking leiden clusters on a CNV embedding by
# eye. Everything downstream inherits that choice.
#
# Estimand: P(cycling | malignant cell, region), decomposed into a shift in
# cell-state COMPOSITION and a change in cycling WITHIN state. Only the second
# is go-or-grow.
# ============================================================

suppressWarnings(suppressMessages({ library(Matrix) }))

## ---- gz reading without R.utils -----------------------------
## data.table::fread() only reads .gz directly when R.utils is installed. Piping
## through zcat avoids the dependency entirely and is faster on big files.
## Defined here so every script in this arm inherits it.
fread_gz <- function(path, ...) {
  if (grepl("\\.gz$", path)) {
    if (requireNamespace("R.utils", quietly = TRUE)) {
      data.table::fread(path, ...)
    } else {
      data.table::fread(cmd = paste("zcat", shQuote(path)), ...)
    }
  } else {
    data.table::fread(path, ...)
  }
}

source(file.path(Sys.getenv("GOGROW_R", unset = "R"), "paths.R"))
RES_DIR <- file.path(RESULTS_ROOT, "schmassmann")
CACHE   <- file.path(RES_DIR, "cache")
TAB_DIR <- file.path(RES_DIR, "tables")
FIG_DIR <- file.path(RES_DIR, "figures")
LOG_DIR <- file.path(PROJ, "logs")
for (d in c(RES_DIR, CACHE, TAB_DIR, FIG_DIR, LOG_DIR))
  if (!dir.exists(d) && !dir.create(d, recursive = TRUE))
    stop("could not create ", d)

DATA_CANDIDATES <- c(file.path(DATA_ROOT, "schmassmann"),
                     file.path(DATA_ROOT, "elife"))
DATA_DIR <- NA_character_
for (d in DATA_CANDIDATES)
  if (file.exists(file.path(d, "GSE197543_UMIsMatrix.txt.gz"))) { DATA_DIR <- d; break }
if (is.na(DATA_DIR))
  stop("GSE197543_UMIsMatrix.txt.gz not found in:\n  ",
       paste(DATA_CANDIDATES, collapse = "\n  "))
message("data dir: ", DATA_DIR)

F_UMI     <- file.path(DATA_DIR, "GSE197543_UMIsMatrix.txt.gz")
F_COLDATA <- file.path(DATA_DIR, "GSE197543_colData.txt.gz")
F_SERIES  <- file.path(DATA_DIR, "GSE197543_series_matrix.txt.gz")
F_COPYKAT <- list.files(DATA_DIR, pattern = "^copykat.*\\.txt$", full.names = TRUE)

## ---- gene sets: one definition across all three arms --------
source(file.path(R_DIR, "gene_sets_resolve.R"))
GENE_SETS <- resolve_gene_sets(R_DIR)
EXPECTED_GS_SIZE <- c(PROLIF = 24, G2M = 14, HYPOXIA = 15, NEURONAL = 15,
                      OLIGO = 9, TUMOUR = 13, INVASION = 15)
.have <- lengths(GENE_SETS)[names(EXPECTED_GS_SIZE)]
if (!identical(as.integer(.have), as.integer(EXPECTED_GS_SIZE)))
  stop("gene sets drifted from the Ivy GAP run -- reconcile before running")
rm(.have)

## ---- QC (notebook values as the starting point) -------------
## The notebook used min_counts 2000, min_genes 700, pct_mt < 15, gene mean
## >= 0.006, then scrublet. Those are reasonable; they are kept but applied
## PER SAMPLE with an adaptive rule alongside, because a fixed cutoff biases
## against whichever region sequenced shallower -- which then manufactures a
## regional cycling difference for free.
QC_MIN_COUNTS <- 2000
QC_MIN_GENES  <- 700
QC_MAX_MITO   <- 15
QC_MAD_N      <- 3
GENE_MEAN_MIN <- 0.006

## ---- inferCNV ------------------------------------------------
## Per patient, with that patient's own immune cells as reference. Pooling
## patients puts between-patient batch into the CNV signal; matched references
## remove it and are more sensitive to subclonal events.
CNV_PER_PATIENT <- TRUE
CNV_REF_PATTERN <- "microglia|myeloid|macrophage|t.?cell|lymph|immune|nk|dc|mono"
CNV_CUT_METHOD  <- "chr7_chr10"   # or "magnitude"
GENE_ORDER      <- file.path(REF_DIR, "gencode_gene_pos.txt")   # written by step 33

## ---- Neftel states (optional) --------------------------------
## Tab-separated, one column per state, gene symbols. If absent, the state
## decomposition in step 38 falls back to the authors' CellAnnotationFine
## labels, which already carry NPC-like / OPC-like / AC-like / MES-like tumour
## cell calls -- so this file is an independent second opinion rather than a
## requirement.
F_NEFTEL <- NULL
for (.p in c(file.path(R_DIR, "neftel_states.tsv"),
             file.path(DATA_DIR, "neftel_states.tsv"),
             file.path(DATA_DIR, "neftel-states.txt"),
             file.path(REF_DIR, "neftel_states.tsv")))
  if (file.exists(.p)) { F_NEFTEL <- .p; break }
if (is.null(F_NEFTEL))
  message("no Neftel states file found -- step 38 will use CellAnnotationFine only")
rm(list = ls(pattern = "^\\.p$"))

## ---- analysis ------------------------------------------------
REGIONS     <- c("center", "periphery")
CONTROL_LOC <- "PBMC"     # blood: nothing here should be called malignant
MIN_CELLS   <- 20
N_BOOT      <- 2000       # hierarchical bootstrap, resampling PATIENTS
N_PERM_COMP <- 1000
SEED        <- 20260809
set.seed(SEED)
N_CORES <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "8"))
message("--- config loaded --- cores: ", N_CORES)
