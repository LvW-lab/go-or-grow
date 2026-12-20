# ============================================================
# 12_darmanis_cnv.R
#
# Call malignant cells from CNV with a stated reference and a stated cut.
#
# NOTE: the published "Neoplastic" label in this
# release is ITSELF CNV-derived -- that is what the CNVs/ folder is. So this
# step is a replication under transparent choices, not an independent check on
# a naive annotation. It still earns its place: the authors' reference set and
# threshold are not visible to us, and disagreement at the periphery is exactly
# where a dilution artefact would hide. But do not write it up as validating a
# label that had no CNV basis.
#
# If CNVs/ turns out to contain per-cell scores, this step becomes optional and
# the published scores can be used directly -- see the ingest block at the end.
#
# Expensive step. Cache it. ~30-90 min on 16 cores for ~3.5k cells.
# ============================================================

R_DIR_BOOT <- Sys.getenv("GOGROW_R", unset = "R")
source(file.path(R_DIR_BOOT, "00_config_sc.R"))
source(file.path(R_DIR_BOOT, "utils_sc.R"))

suppressWarnings(suppressMessages({
  library(Seurat)
  library(infercnv)
}))

if (!file.exists(GENE_ORDER))
  stop("GENE_ORDER not found: ", GENE_ORDER,
       "\nProvide a symbol-keyed hg38 inferCNV gene order file there, ",
       "or use the default 12b route (published CNV vectors).")

srt <- readRDS(file.path(CACHE, "darmanis_qc.rds"))

## reference = annotated non-neoplastic types; observation = neoplastic
ann <- data.frame(cell = colnames(srt), group = srt$type_pub, stringsAsFactors = FALSE)
if (CNV_AUTO_REF) {
  is_obs <- ann$group %in% CNV_OBS_TYPES
} else {
  is_obs <- !(ann$group %in% CNV_REF_TYPES)
}
ann$group <- ifelse(is_obs, paste0("obs_", ann$group), paste0("ref_", ann$group))
cat("\nobserved types: ", paste(sort(unique(srt$type_pub[is_obs])), collapse = ", "),
    "\nreference types: ", paste(sort(unique(srt$type_pub[!is_obs])), collapse = ", "),
    "\n", sep = "")

hr("inferCNV groups")
print(table(ann$group))
ref_names <- grep("^ref_", unique(ann$group), value = TRUE)
if (length(ref_names) == 0)
  stop("no reference cells. CNV_REF_TYPES does not match type_pub values:\n  ",
       paste(unique(srt$type_pub), collapse = " | "))
n_ref <- sum(grepl("^ref_", ann$group))
msg("reference cells: ", n_ref)
if (n_ref < 200)
  message("WARNING: thin reference (", n_ref, " cells). CNV calls will be noisy.")

ann_f <- file.path(CACHE, "infercnv_annot.txt")
write.table(ann, ann_f, sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = FALSE)

cnv_dir <- file.path(RES_DIR, "infercnv")
dir.create(cnv_dir, showWarnings = FALSE, recursive = TRUE)

obj <- infercnv::CreateInfercnvObject(
  raw_counts_matrix = GetAssayData(srt, layer = "counts"),
  annotations_file  = ann_f,
  delim             = "\t",
  gene_order_file   = GENE_ORDER,
  ref_group_names   = ref_names
)

obj <- infercnv::run(
  obj,
  cutoff             = 1,        # SMART-seq2 full length -> 1, not 0.1
  out_dir            = cnv_dir,
  cluster_by_groups  = FALSE,
  denoise            = TRUE,
  HMM                = FALSE,    # HMM is slow and we only need a per-cell score
  num_threads        = N_CORES,
  no_plot            = FALSE,
  save_rds           = TRUE
)

## per-cell CNV signal = mean squared deviation from neutral
resid <- obj@expr.data
cnv_score <- colMeans((resid - 1)^2)

is_ref <- grepl("^ref_", ann$group[match(names(cnv_score), ann$cell)])
cut <- quantile(cnv_score[is_ref], CNV_CUT_QUANTILE, na.rm = TRUE)
msg("CNV threshold (q", CNV_CUT_QUANTILE, " of reference): ", signif(cut, 4))

srt$cnv_score <- cnv_score[colnames(srt)]
srt$malignant <- srt$cnv_score > cut

pubmal <- if (!is.null(srt$malignant_pub)) srt$malignant_pub else srt$type_pub == "Neoplastic"

hr("CNV call vs PUBLISHED label")
print(table(published = srt$type_pub, cnv_malignant = srt$malignant))

hr("CNV call vs published, WITHIN PERIPHERY -- the disagreement that matters")
i <- srt$region == "periphery"
print(table(published = srt$type_pub[i], cnv_malignant = srt$malignant[i]))

hr("malignant cells by patient x region (CNV call)")
print(table(srt$patient[srt$malignant], srt$region[srt$malignant]))

hr("malignant cells by patient x region (published label)")
print(table(srt$patient[pubmal], srt$region[pubmal]))

## Concordance is a reportable result in itself. If the two definitions
## disagree mostly at the periphery, say so and run H1 under both.
conc <- mean(srt$malignant == pubmal)
msg("overall concordance CNV vs published: ", round(conc, 3))
srt$malignant_pub <- pubmal

save_table(data.frame(cell = colnames(srt), patient = srt$patient,
                      region = srt$region, type_pub = srt$type_pub,
                      cnv_score = srt$cnv_score,
                      malignant_cnv = srt$malignant,
                      malignant_pub = pubmal),
           "malignant_calls")

saveRDS(srt, file.path(CACHE, "darmanis_cnv.rds"))
msg("saved darmanis_cnv.rds")
mem_note()


## ---- optional: ingest the published per-cell CNV output -----
## The gbmseq release ships a CNVs/ folder. If it holds a per-cell score we can
## compare it to ours directly -- two CNV estimates agreeing is much stronger
## than either alone, and if they disagree specifically at the periphery that
## is the finding.
if (dir.exists(F_CNVDIR)) {
  hr("published CNVs/ folder")
  ff <- list.files(F_CNVDIR, recursive = TRUE)
  print(utils::head(ff, 40))
  msg(length(ff), " files. Inspect these and, if a per-cell table exists, ",
      "load it here and correlate against srt$cnv_score.")
} else {
  msg("no CNVs/ folder at ", F_CNVDIR, " -- skipping published-CNV cross-check")
}
