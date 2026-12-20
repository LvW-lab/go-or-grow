# ============================================================
# 00_config_sc.R -- Darmanis GSE84465 arm of the go-or-grow project
#
# Uses the processed release from http://gbmseq.org/ rather than the raw GEO
# supplementary + series matrix. The processed metadata carries the patient /
# location annotation directly.
#
# Estimand: P(cycling | malignant cell, region)
#   H1 regional      : does that probability drop at the periphery?
#   H2 cell-intrinsic: within malignant cells, is invasion anti-correlated
#                      with cycling BEYOND the compositional null?
# ============================================================

suppressWarnings(suppressMessages({
  library(Matrix)
}))

## ---- paths -------------------------------------------------
source(file.path(Sys.getenv("GOGROW_R", unset = "R"), "paths.R"))
RES_DIR  <- file.path(RESULTS_ROOT, "darmanis")
CACHE    <- file.path(RES_DIR, "cache")
TAB_DIR  <- file.path(RES_DIR, "tables")
FIG_DIR  <- file.path(RES_DIR, "figures")
LOG_DIR  <- file.path(PROJ, "logs")

for (d in c(RES_DIR, CACHE, TAB_DIR, FIG_DIR, LOG_DIR)) {
  if (!dir.exists(d)) {
    ok <- dir.create(d, recursive = TRUE)
    if (!ok) stop("could not create directory: ", d)
  }
}

## ---- locate the gbmseq.org processed files -----------------
## Expected in data/darmanis/. Keep source data out of results/*/cache/:
## a `rm cache/*.rds` to force a rerun should never touch a download.
DATA_CANDIDATES <- c(
  file.path(DATA_ROOT, "darmanis")
)
REQUIRED <- c("GBM_metadata.csv", "GBM_raw_gene_counts.csv")
DATA_DIR <- NA_character_
for (d in DATA_CANDIDATES) {
  if (dir.exists(d) && all(file.exists(file.path(d, REQUIRED)))) { DATA_DIR <- d; break }
}
if (is.na(DATA_DIR))
  stop("could not find ", paste(REQUIRED, collapse = " + "), " in any of:\n  ",
       paste(DATA_CANDIDATES, collapse = "\n  "),
       "\nDownload from http://gbmseq.org/ or add the directory to DATA_CANDIDATES.")
message("data dir: ", DATA_DIR)

F_META   <- file.path(DATA_DIR, "GBM_metadata.csv")
F_RAW    <- file.path(DATA_DIR, "GBM_raw_gene_counts.csv")
F_NORM   <- file.path(DATA_DIR, "GBM_normalized_gene_counts.csv")
F_TSNE   <- file.path(DATA_DIR, "GBM_TSNE.csv")
F_CNVDIR <- file.path(DATA_DIR, "CNVs")

## Build from RAW counts, not the normalised matrix. inferCNV wants counts, and
## the module scores have to be computed on the same log-normalisation as the
## Ivy GAP arm. The normalised file is used only as a cross-check that
## our normalisation reproduces theirs.

## ---- gene sets ---------------------------------------------
## Reuse the EXACT sets from the Ivy GAP arm. Cross-dataset comparability is
## the whole point; silently redefining them here would make the two arms
## non-comparable and nobody would notice.
##
## They live inside 01_ivygap_gogrow.R, which also RUNS the analysis, so we
## parse rather than source. See R/gene_sets_resolve.R.
source(file.path(R_DIR, "gene_sets_resolve.R"))
GENE_SETS <- resolve_gene_sets(R_DIR)

EXPECTED_GS_SIZE <- c(PROLIF = 24, G2M = 14, HYPOXIA = 15,
                      NEURONAL = 15, OLIGO = 9, TUMOUR = 13, INVASION = 15)
.have <- lengths(GENE_SETS)[names(EXPECTED_GS_SIZE)]
if (any(is.na(.have)) || !identical(as.integer(.have), as.integer(EXPECTED_GS_SIZE))) {
  message("GENE_SETS sizes differ from the Ivy GAP run:")
  print(data.frame(set = names(EXPECTED_GS_SIZE),
                   expected = as.integer(EXPECTED_GS_SIZE),
                   found = as.integer(.have)))
  message("Sets found: ", paste(names(GENE_SETS), collapse = ", "))
  stop("gene sets have drifted, or the wrong object was picked up. ",
       "Reconcile before running -- or bump EXPECTED_GS_SIZE deliberately ",
       "and note it in the log.")
}
rm(.have)

## ---- QC ----------------------------------------------------
QC_MAD_N        <- 3      # MADs on log10 scale
QC_MIN_GENES    <- 500    # hard floor; SMART-seq2 should clear this easily
QC_MAX_MITO_ABS <- 40     # absolute ceiling on top of the adaptive rule (%)

## ---- malignant calling -------------------------------------
## NOTE: the published "Neoplastic" label is
## ITSELF CNV-derived (that is what the CNVs/ folder in this release is). So
## step 12 is a replication with a stated reference set and a stated threshold,
## not an independent check on a naive annotation. Still worth running -- their
## reference choice and cut are not visible to us, and disagreement at the
## periphery is exactly where a dilution artefact would hide -- but do not
## write it up as validating a label that had no CNV basis.
CNV_OBS_TYPES <- c("Neoplastic")
CNV_AUTO_REF  <- TRUE   # TRUE: every non-neoplastic annotated type is reference
CNV_REF_TYPES <- c("Oligodendrocyte", "Immune cell", "Vascular", "Neuron",
                   "Astocyte", "Astrocyte", "OPC")   # used when CNV_AUTO_REF=FALSE
## Symbol-keyed inferCNV gene order file (hg38). Only needed for step 12;
## the default route (12b) uses the published CNV vectors instead.
GENE_ORDER    <- file.path(REF_DIR, "gencode_v38_gene_pos_hg38.txt")
if (!file.exists(GENE_ORDER))
  message("NOTE: GENE_ORDER not found at ", GENE_ORDER, " (needed for step 12 only)")
CNV_CUT_QUANTILE <- 0.95

## ---- cycling definition ------------------------------------
CYCLING_CUT       <- 0
CYCLING_CUT_SWEEP <- c(0, 0.10, 0.25)

## ---- statistics --------------------------------------------
N_PERM_COMP <- 1000
SEED        <- 20260808
set.seed(SEED)

## ---- compute -----------------------------------------------
N_CORES <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "8"))

message("--- config loaded ---")
message("  results: ", RES_DIR)
message("  cores  : ", N_CORES)
