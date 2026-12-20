# ============================================================
# 35_infercnv.R -- per-patient inferCNV.  Run as a SLURM array, one patient
# per task:  sbatch --array=1-5 slurm/35_infercnv.sh
#
# REFERENCE: tissue-resident microglia + macrophages from center AND periphery
# of the SAME patient. Not PBMC myeloid cells -- blood and brain myeloid have
# different baselines, and that difference would be read as copy number.
# Drawing the reference from both regions matters too: a reference taken only
# from the core would make region-specific technical variation look like CNV in
# periphery cells, which is precisely the artefact this arm exists to avoid.
#
# OBSERVATIONS: the CD45- compartment PLUS tissue T / NK / B cells. Those
# lymphocytes are certainly not malignant, so their CNV scores give an
# empirical null distribution from inside the same run -- which beats any
# threshold picked from the shape of the data (step 36 uses it as the cut).
# ============================================================
R_DIR_BOOT <- Sys.getenv("GOGROW_R", unset = "R")
source(file.path(R_DIR_BOOT, "30_config_sch.R"))
suppressWarnings(suppressMessages({ library(Seurat); library(infercnv) }))
msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")

if (!file.exists(GENE_ORDER)) stop("gene order file missing: ", GENE_ORDER,
                                   "\nRun R/33_gene_order.R first.")
srt <- readRDS(file.path(CACHE, "sch_qc.rds"))

pats <- sort(unique(srt$patient))
idx <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "0"))
todo <- if (idx > 0) pats[idx] else pats
msg("patients this task: ", paste(todo, collapse = ", "))

REF_TYPES <- c("Microglia", "Macrophages")
NEG_TYPES <- c("CD4+ T cells", "CD8+ T cells", "NK cells", "B cells")

for (p in todo) {
  msg("=== patient ", p, " ===")
  keep <- srt$patient == p & srt$region %in% REGIONS &
          srt$CellAnnotation %in% c("CD45- cells", REF_TYPES, NEG_TYPES)
  sub <- subset(srt, cells = colnames(srt)[keep])
  grp <- ifelse(sub$CellAnnotation %in% REF_TYPES, "ref_myeloid",
         ifelse(sub$CellAnnotation %in% NEG_TYPES, "obs_lymphoid",
                paste0("obs_CD45neg_", sub$region)))
  print(table(grp))
  if (sum(grp == "ref_myeloid") < 100) {
    message("patient ", p, ": only ", sum(grp == "ref_myeloid"),
            " reference cells -- CNV will be noisy. Flag in the methods.")
  }

  ann_f <- file.path(CACHE, paste0("annot_", p, ".txt"))
  write.table(data.frame(cell = colnames(sub), group = grp), ann_f, sep = "\t",
              quote = FALSE, row.names = FALSE, col.names = FALSE)
  out_dir <- file.path(RES_DIR, "infercnv", p)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  obj <- infercnv::CreateInfercnvObject(
    raw_counts_matrix = GetAssayData(sub, layer = "counts"),
    annotations_file  = ann_f, delim = "\t",
    gene_order_file   = GENE_ORDER,
    ref_group_names   = "ref_myeloid")

  infercnv::run(obj,
                cutoff = 0.1,              # 10x
                out_dir = out_dir,
                cluster_by_groups = TRUE,
                denoise = TRUE,
                HMM = FALSE,               # only per-cell scores are needed
                num_threads = N_CORES,
                no_plot = FALSE,
                save_rds = TRUE)
  msg("patient ", p, " done -> ", out_dir)
}
