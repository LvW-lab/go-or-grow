# ============================================================
# 40_figures.R -- QC and result figures, ordered so the panels that could
# invalidate everything come first. 1-6 are trust; 7-11 are results.
# ============================================================
R_DIR_BOOT <- Sys.getenv("GOGROW_R", unset = "R")
source(file.path(R_DIR_BOOT, "30_config_sch.R"))
suppressWarnings(suppressMessages({ library(Seurat); library(ggplot2) }))
theme_set(theme_bw(base_size = 11))
srt <- readRDS(file.path(CACHE, "sch_scored.rds"))
md <- srt@meta.data
core <- md[md$region %in% REGIONS, ]
mal <- core[core$malignant, ]
pc <- intersect(c("CellCyclePhase", "phase", "phase_filtered"), colnames(md))
mal$cyc <- as.integer(as.character(mal[[pc[1]]]) %in% c("S", "G2M"))

pdf(file.path(FIG_DIR, "schmassmann_qc_report.pdf"), width = 9, height = 6)
add <- function(nm, p) {
  r <- try(print(p), silent = TRUE)
  if (inherits(r, "try-error")) message("panel failed: ", nm)
  try(ggsave(file.path(FIG_DIR, paste0(nm, ".png")), p, width = 9, height = 6, dpi = 150),
      silent = TRUE)
}

add("01_cnv_by_group", ggplot(core[!is.na(core$cnv_group), ],
      aes(cnv_gbm, fill = cnv_group)) +
      geom_density(alpha = .45) + facet_wrap(~patient, scales = "free_y") +
      labs(title = "1. chr7-chr10 score by cell group",
           subtitle = "obs_lymphoid is the empirical null: certainly non-malignant cells from the same run.\nIt should sit near zero, separated from the CD45- groups. Overlap = the call fails."))

add("02_malignant_counts", ggplot(as.data.frame(table(mal$patient, mal$region)),
      aes(Var2, Freq, fill = Var2)) + geom_col() +
      geom_text(aes(label = Freq), vjust = -.3, size = 3) +
      facet_wrap(~Var1) +
      labs(title = "2. Malignant cells per patient per region",
           subtitle = "Below ~20 in a bar, that patient/region informs nothing. This decides whether\nthe arm is a test or a description.", y = "cells", x = NULL))

add("03_depth", ggplot(mal, aes(region, log_genes, fill = region)) +
      geom_violin(alpha = .5, scale = "width") + geom_boxplot(width = .15, outlier.size = .3) +
      facet_wrap(~patient) +
      labs(title = "3. Genes detected, malignant cells only",
           subtitle = "A cycling call is a threshold on a depth-dependent score, so a regional depth\ngap manufactures a regional cycling difference on its own."))

add("04_depth_vs_cycling", ggplot(mal, aes(log_genes, cc_max, colour = region)) +
      geom_point(size = .5, alpha = .3) + geom_smooth(method = "loess", linewidth = .7) +
      labs(title = "4. Cycling score vs detection depth",
           subtitle = "Vertical separation between the curves AT MATCHED DEPTH is the part of H1 that\ndepth cannot explain."))

if (length(pc) > 1) {
  long <- do.call(rbind, lapply(pc, function(c)
    data.frame(region = mal$region, phase = as.character(mal[[c]]), defn = c)))
  add("05_phase_definitions", ggplot(long, aes(region, fill = phase)) +
        geom_bar(position = "fill") + facet_wrap(~defn) +
        labs(title = "5. Phase composition by region, under each definition",
             subtitle = "Disagreement here caps how strongly anything can be claimed.", y = "proportion"))
}

for (sc in intersect(c("neftel_state", "CellAnnotationFine"), colnames(mal))) {
  add(paste0("06_state_composition_", sc), ggplot(mal, aes(region, fill = .data[[sc]])) +
        geom_bar(position = "fill") + facet_wrap(~patient) +
        labs(title = paste0("6. State composition by region (", sc, ")"),
             subtitle = "If this differs, a raw cycling difference may be composition rather than\ngo-or-grow. Panel 8 separates them.", y = "proportion"))
  add(paste0("08_cycling_within_state_", sc),
      ggplot(aggregate(cyc ~ get(sc) + region, data = mal, FUN = mean),
             aes(`get(sc)`, cyc, fill = region)) +
        geom_col(position = "dodge") +
        theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
        labs(title = paste0("8. Cycling WITHIN state, by region (", sc, ")"),
             subtitle = "This is the go-or-grow comparison; panel 6 is the alternative explanation.",
             x = NULL, y = "cycling fraction"))
}

f <- file.path(TAB_DIR, paste0("38_per_patient_", pc[1], "__S_or_G2M.tsv"))
if (file.exists(f)) {
  per <- read.delim(f)
  add("07_h1_per_patient", ggplot(per, aes(region, p_cycling, colour = region)) +
        geom_point(size = 3) + geom_errorbar(aes(ymin = lo, ymax = hi), width = .15) +
        geom_text(aes(label = paste0("n=", n_cells)), vjust = -1.2, size = 3, show.legend = FALSE) +
        facet_wrap(~patient) +
        labs(title = "7. H1: P(cycling | malignant) per patient",
             subtitle = "Wilson intervals. Read direction consistency across patients, not the width of\nany single interval.", y = "cycling fraction"))
}

for (t in c("PROLIF", "cc_max")) {
  f <- file.path(CACHE, paste0("h2_null_", t, ".rds"))
  if (!file.exists(f)) next
  r <- readRDS(f)
  add(paste0("09_h2_null_", t), ggplot(data.frame(rho = r$null), aes(rho)) +
        geom_histogram(bins = 50, fill = "grey70") +
        geom_vline(xintercept = r$observed, colour = "red", linewidth = 1) +
        geom_vline(xintercept = quantile(r$null, c(.025, .975)), linetype = 2) +
        labs(title = paste0("9. H2 vs ", t, ": observed (red) against the expression-matched null"),
             subtitle = "Inside the band = artefact of scoring two modules off one library."))
}

add("10_invasion_vs_neuronal", ggplot(mal, aes(INVASION, NEURONAL, colour = region)) +
      geom_point(size = .5, alpha = .3) + geom_smooth(method = "lm", se = FALSE) +
      labs(title = "10. Is INVASION reading normal brain?",
           subtitle = "If it tracks the neuronal signature, this is the Ivy GAP purity trap again."))

dev.off()
cat("wrote ", file.path(FIG_DIR, "schmassmann_qc_report.pdf"), "\n", sep = "")
