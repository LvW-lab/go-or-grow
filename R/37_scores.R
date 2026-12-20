# ============================================================
# 37_scores.R -- symbol mapping, cycling calls, module scores, Neftel states.
#
# Three cycling definitions are computed and ALL carried forward: the authors'
# CellCyclePhase, Tirosh via Seurat, and Tirosh with the MCM/PCNA/RRM genes
# removed (they inflate OPC/NPC-like cells). Dropping those genes is a real
# concern, but hand-picking genes is a researcher degree of freedom -- and
# picking afterwards whichever gives the cleaner regional answer is the trap.
# If the three disagree, that caps what can be claimed and belongs in the paper.
# ============================================================
R_DIR_BOOT <- Sys.getenv("GOGROW_R", unset = "R")
source(file.path(R_DIR_BOOT, "30_config_sch.R"))
suppressWarnings(suppressMessages({ library(Seurat); library(data.table) }))
msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")
hr <- function(x) cat("\n=========== ", x, " ===========\n", sep = "")

srt <- readRDS(file.path(CACHE, "sch_malignant.rds"))

## ---- Ensembl -> symbol ---------------------------------------
MAP <- file.path(dirname(GENE_ORDER), "ensembl_to_symbol.tsv")
if (!file.exists(MAP)) stop("run R/33_gene_order.R first (writes ", MAP, ")")
map <- fread(MAP)
sym <- map$symbol[match(rownames(srt), map$ensembl)]
keep <- !is.na(sym) & nzchar(sym)
msg("genes mapped to symbols: ", sum(keep), " of ", nrow(srt))

cnt <- GetAssayData(srt, layer = "counts")[keep, ]
rownames(cnt) <- make.unique(sym[keep])
sy <- CreateSeuratObject(counts = cnt, meta.data = srt@meta.data)
sy <- NormalizeData(sy, verbose = FALSE)

## ---- cycling -------------------------------------------------
## REFERENCE POPULATION MATTERS. CellCycleScoring is relative: each cell's S and
## G2M genes are compared against control bins drawn from the cells in the
## object, and G1 is assigned only when BOTH scores are negative. Score against
## all 45k cells -- two thirds of them quiescent PBMC lymphocytes and monocytes
## -- and nearly every malignant cell comes out positive on something, giving
## an absurd ~99% "cycling" fraction with the G1 class all but empty.
##
## The convention (Tirosh, Neftel, and the notebook this arm replaces) is to
## score cell cycle WITHIN the malignant compartment. That is the primary
## definition here. A CD45-negative-compartment version is kept as a sensitivity
## check, and an all-cells version is computed ONLY so the diagnostic below can
## show how badly the wrong reference distorts things.
S_FULL <- cc.genes.updated.2019$s.genes
G2M    <- cc.genes.updated.2019$g2m.genes
INFLATORS <- c("MCM2","MCM4","MCM5","MCM6","PCNA","RRM1","RRM2","RFC2","NASP",
               "RAD51AP1","GMNN","SLBP","CCNE2","POLD3","MSH2","ATAD2","RAD51",
               "CDC6","PRIM1","UNG","TYMS","GINS2","BLM")
S_FILT <- setdiff(S_FULL, INFLATORS)

REF_SETS <- list(
  malignant = colnames(srt)[srt$malignant %in% TRUE],
  cd45neg   = colnames(srt)[srt$CellAnnotation == "CD45- cells"],
  allcells  = colnames(srt)
)
msg("cell cycle reference sets: ",
    paste(sprintf("%s=%d", names(REF_SETS), lengths(REF_SETS)), collapse = ", "))

score_cc <- function(sg, g2, suffix, cells, ref_name) {
  sg <- intersect(sg, rownames(sy)); g2 <- intersect(g2, rownames(sy))
  if (length(cells) < 50) { message("reference ", ref_name, " too small"); return(NULL) }
  tmp <- subset(sy, cells = cells)
  tmp <- CellCycleScoring(tmp, s.features = sg, g2m.features = g2, set.ident = FALSE)
  nm <- function(x) if (ref_name == "malignant") paste0(x, suffix)
                    else paste0(x, suffix, "_", ref_name)
  for (col in c("S.Score", "G2M.Score", "Phase")) {
    v <- rep(NA, ncol(srt)); names(v) <- colnames(srt)
    v[colnames(tmp)] <- tmp[[col]][, 1]
    out <- switch(col, S.Score = "S_score", G2M.Score = "G2M_score", Phase = "phase")
    srt[[nm(out)]] <<- unname(v)
  }
}

for (rn in names(REF_SETS)) {
  score_cc(S_FULL, G2M, "",          REF_SETS[[rn]], rn)
  score_cc(S_FILT, G2M, "_filtered", REF_SETS[[rn]], rn)
}
srt$cc_max <- pmax(srt$S_score, srt$G2M_score)

hr("WHY THE REFERENCE MATTERS -- cycling fraction among malignant cells")
mal_i <- which(srt$malignant %in% TRUE)
pcols <- grep("^phase", colnames(srt@meta.data), value = TRUE)
cmp <- data.frame(definition = c(pcols, "CellCyclePhase"),
                  frac_cycling = sapply(c(pcols, "CellCyclePhase"), function(c) {
                    v <- as.character(srt@meta.data[[c]][mal_i])
                    round(mean(v %in% c("S", "G2M"), na.rm = TRUE), 4) }),
                  row.names = NULL)
print(cmp)
cat("\nA malignant cycling fraction near 1.0 means the reference population was\n",
    "wrong, not that the tumour is fully proliferative. Ki67 in GBM runs ~15-40%.\n",
    "The *_allcells columns should show exactly that failure; the unsuffixed\n",
    "(malignant-referenced) ones are the primary definition.\n", sep = "")

hr("sanity: cycling fraction by cell type, malignant-referenced scoring")
print(round(prop.table(table(srt$CellAnnotation,
                             as.character(srt$phase) %in% c("S", "G2M")), 1)[, 2], 3))
cat("\nOnly malignant-compartment cells are scored under the primary definition,\n",
    "so other rows are NaN by design. Under *_allcells, resting T cells scoring\n",
    "as cycling is the tell that the reference was too broad.\n", sep = "")

## malignant cells in the two tumour regions -- used by the crosstabs below
i <- srt$malignant %in% TRUE & srt$region %in% REGIONS
msg("malignant cells in center/periphery: ", sum(i))

hr("agreement between definitions (malignant cells)")
print(table(authors = srt$CellCyclePhase[mal_i], ours = srt$phase[mal_i]))
print(table(ours = srt$phase[mal_i], filtered = srt$phase_filtered[mal_i]))

## ---- shared module scores ------------------------------------
gs <- lapply(GENE_SETS, function(g) intersect(g, rownames(sy)))
hr("G2M-only agreement -- the definition that does NOT depend on S")
## The S call is where the MCM/PCNA/RRM inflation bites, and this malignant
## compartment is mostly NPC-like and OPC-like, exactly the cells those genes
## distort. G2M markers do not share that problem, so G2M-only is the cleaner
## contrast even though it uses fewer cells.
g2m_defs <- c("phase", "phase_filtered", "CellCyclePhase")
g2m_defs <- intersect(g2m_defs, colnames(srt@meta.data))
print(data.frame(definition = g2m_defs,
                 frac_G2M = sapply(g2m_defs, function(c)
                   round(mean(as.character(srt@meta.data[[c]][i]) == "G2M",
                              na.rm = TRUE), 4)),
                 row.names = NULL))
cat("\nNote on interpretation: a Seurat/Tirosh phase call is RELATIVE -- G1 is\n",
    "assigned only when both S and G2M scores fall below zero, so scoring a\n",
    "population against itself partitions it and roughly half the cells land\n",
    "outside G1 by construction. The ~48% here is therefore NOT a proliferative\n",
    "fraction and should not be compared with Ki67 (15-40% in GBM). It is still\n",
    "valid for comparing regions, because both are scored on one scale. The\n",
    "G2M fraction above is the closer analogue of a mitotic index.\n", sep = "")

hr("gene set coverage (must match the Ivy GAP / Darmanis arms)")
print(data.frame(set = names(gs), total = lengths(GENE_SETS),
                 found = lengths(gs), row.names = NULL))
if (length(gs$PROLIF) < 0.5 * length(GENE_SETS$PROLIF))
  stop("PROLIF coverage too low -- symbol mapping failed")
sy <- AddModuleScore(sy, features = gs, name = "MS_", nbin = 24, ctrl = 50, seed = SEED)
k <- grep("^MS_", colnames(sy@meta.data))
for (j in seq_along(gs)) srt[[names(gs)[j]]] <- sy@meta.data[[k[j]]]

## ---- Neftel states -------------------------------------------
## Two routes, reported side by side: our own scores, and the authors'
## CellAnnotationFine tumour labels. The decomposition in step 38 is run under
## both, because a state assignment is a modelling choice and the conclusion
## should not depend on which one we happened to prefer.
if (exists("F_NEFTEL") && !is.null(F_NEFTEL) && file.exists(F_NEFTEL)) {
  nf <- fread(F_NEFTEL)
  ## Accept either layout: WIDE (one column per state, gene symbols beneath --
  ## the neftel-states.txt from the notebook) or LONG (two columns: state,
  ## gene). Both files exist in the notebook's tree and either could get copied
  ## over by accident.
  if (ncol(nf) == 2) {
    msg("Neftel file is long format -- grouping column 2 by column 1")
    st <- split(toupper(as.character(nf[[2]])), as.character(nf[[1]]))
  } else {
    msg("Neftel file is wide format -- one column per state")
    st <- lapply(nf, function(x) toupper(as.character(x)))
  }
  ## strip blanks and any stray carriage returns from a Windows transfer
  st <- lapply(st, function(g) {
    g <- trimws(gsub("\r", "", g))
    g[!is.na(g) & nzchar(g) & g != "NA"]
  })
  msg("states: ", paste(names(st), collapse = ", "))
  if (any(grepl("^ENSG", unlist(st))))
    message("These look like Ensembl ids, but scoring runs on symbols here. ",
            "Use the symbol version (neftel-states.txt), not neftel-ensemble.txt.")
  st_all <- st
  st <- lapply(st, function(g) intersect(g, rownames(sy)))
  print(data.frame(state = names(st), total = lengths(st_all),
                   found = lengths(st), row.names = NULL))
  st <- st[lengths(st) >= 5]
  if (!length(st)) stop("no Neftel state retained >= 5 genes -- check the file ",
                        "layout and that symbols match")
  sy <- AddModuleScore(sy, features = st, name = "NF_", nbin = 24, ctrl = 50, seed = SEED)
  k <- grep("^NF_", colnames(sy@meta.data))
  M <- as.matrix(sy@meta.data[, k, drop = FALSE]); colnames(M) <- names(st)
  for (j in seq_along(st)) srt[[paste0("nf_", names(st)[j])]] <- M[, j]
  srt$neftel_state <- colnames(M)[max.col(M, ties.method = "first")]
  hr("our Neftel state x region (malignant cells)")
  print(table(srt$neftel_state[i], srt$region[i]))
} else {
  message("no Neftel states file -- our own state scores are skipped and the ",
          "decomposition in step 38 rests solely on the authors' ",
          "CellAnnotationFine labels. That is workable (they already carry ",
          "NPC-like / OPC-like / AC-like / MES-like calls) but it removes the ",
          "independent second opinion, so note it in the methods.")
}
hr("authors' CellAnnotationFine x region (malignant cells)")
print(table(srt$CellAnnotationFine[i], srt$region[i]))

## ---- two-evidence malignant set ------------------------------
## The CNV call and the authors' CellAnnotationFine come from orthogonal
## evidence: copy number vs expression clustering. Requiring BOTH gives a
## high-precision set. The crosstab below is an INDEPENDENT check on the
## false-positive rate -- better than the model-based PPV in step 41, because it
## does not assume the lymphocyte quantile transfers to the CD45- compartment.
if ("CellAnnotationFine" %in% colnames(srt@meta.data)) {
  auth_tum <- grepl("tumor cells", srt$CellAnnotationFine, ignore.case = TRUE)
  srt$author_tumour <- auth_tum
  srt$malignant_strict <- (srt$malignant %in% TRUE) & auth_tum

  hr("independent PPV: how many CNV-called malignant cells does the authors' annotation call tumour?")
  for (r in REGIONS) {
    j <- (srt$malignant %in% TRUE) & srt$region == r
    cat("\n-- ", r, " (n = ", sum(j), ") --\n", sep = "")
    print(sort(table(srt$CellAnnotationFine[j]), decreasing = TRUE))
    cat("tumour-annotated fraction: ", round(mean(auth_tum[j]), 3), "\n", sep = "")
  }
  cat("\nThis fraction IS an empirical PPV, and it does not depend on the\n",
      "lymphocyte-quantile model. If it is far lower in the periphery, the\n",
      "periphery malignant set is mostly normal cells -- and since those do not\n",
      "cycle, they drag the periphery cycling fraction down and manufacture\n",
      "exactly the deficit go-or-grow predicts.\n", sep = "")

  hr("two-evidence malignant cells per patient per region")
  print(table(srt$patient[srt$malignant_strict], srt$region[srt$malignant_strict]))
  cat("\nThis is the set to lead with. It costs cells but removes the confound.\n",
      sep = "")
}

srt$log_depth <- log10(srt$corrected_depth + 1)
srt$log_genes <- log10(srt$NumberDetectedGenes + 1)
saveRDS(srt, file.path(CACHE, "sch_scored.rds"))
write.table(srt@meta.data, file.path(TAB_DIR, "37_cell_level.tsv"), sep = "\t",
            quote = FALSE, row.names = TRUE)
msg("saved sch_scored.rds")
