# go-or-grow

Analysis code for the paper *[title, authors, journal/DOI to be added]*.

This repository tests the "go-or-grow" hypothesis in glioblastoma: that invading tumour cells proliferate less than cells in the tumour core. It uses three independent datasets:

| Arm | Data | Scripts |
|---|---|---|
| Ivy GAP | Laser-microdissected bulk RNA-seq by anatomic structure ([Ivy Glioblastoma Atlas](https://glioblastoma.alleninstitute.org/)) | `R/ivygap_download.R`, `R/01_*`, `R/50_*`, `R/51_*` |
| Darmanis | Single-cell SMART-seq2, core and periphery, GEO [GSE84465](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84465) (processed release from [gbmseq.org](http://gbmseq.org/)) | `R/00_*`, `R/09_*` to `R/16_*` |
| Schmassmann | Single-cell RNA-seq, center and periphery, GEO [GSE197543](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE197543) | `R/30_*` to `R/49_*` |

All three arms share one definition of the gene sets (`R/gene_sets_gogrow.R`).

## Layout

```
R/        analysis scripts, numbered in run order; R/paths.R holds every path
py/       publication figures, drawn from the tables the R scripts export
slurm/    SLURM batch scripts, one per step, plus run_all*.sh chains
data/     downloaded source data   (not tracked)
ref/      reference files          (not tracked)
results/  caches, tables, figures  (not tracked)
```

All scripts are run from the repository root. Paths can be overridden with the environment variables `GOGROW_DATA`, `GOGROW_REF`, `GOGROW_RES` and `GOGROW_ROOT` (see `R/paths.R`).

## Requirements

- R 4.4 with Seurat, infercnv, Matrix, data.table, dplyr, tidyr, ggplot2, metafor. Run `R/install_packages.R` for the remaining packages (sandwich, lmtest, scDblFinder, EnsDb.Hsapiens.v86 and others).
- Python 3 with numpy, pandas and matplotlib, for the figures in `py/`.

## Data

Place the downloaded files as follows:

- `data/ivygap/`: fetched by `Rscript R/ivygap_download.R`.
- `data/darmanis/`: the gbmseq.org release (`GBM_metadata.csv`, `GBM_raw_gene_counts.csv`, `CNVs/`, `GEO_upload/`).
- `data/schmassmann/`: `GSE197543_UMIsMatrix.txt.gz`, `GSE197543_colData.txt.gz` and `GSE197543_series_matrix.txt.gz` from GEO.

## Running

The heavy steps were run on an HPC cluster under SLURM. The scripts in `slurm/` request the resources each step needed. Edit `--partition` for your cluster, and set `RSCRIPT=/path/to/Rscript` if `Rscript` is not on the `PATH` inside batch jobs. Submit from the repository root:

```bash
mkdir -p logs

# Ivy GAP
Rscript R/ivygap_download.R
Rscript R/01_ivygap_gogrow.R
sbatch slurm/51_get_estimate.sh          # ESTIMATE signatures, run once
sbatch slurm/50_ivygap_export.sh
python py/make_ivygap_figures.py --tables results/ivygap/tables --out results/ivygap/figures

# Darmanis
sbatch slurm/09_annotation.sh
sbatch slurm/10_build.sh                 # INSPECT=1 by default: checks metadata only
bash   slurm/run_all.sh                  # 10 -> 11 -> 12b -> 13-15, chained
sbatch slurm/16_figures.sh

# Schmassmann
sbatch slurm/31_inspect.sh               # optional schema checks (31, 32_matrix_probe)
bash   slurm/run_all_sch.sh              # 33 -> 40, chained; 35 is a per-patient array
sbatch slurm/41_threshold.sh
sbatch slurm/45_final.sh
sbatch slurm/46_figures.sh
sbatch slurm/47_ccdiag.sh
sbatch slurm/48_final_g2m.sh
sbatch slurm/49_figures.sh
python py/make_figures.py --tables results/schmassmann/tables --out results/schmassmann/figures/final
```

`R/43_contamination_bounds.R` has no batch script and can be run directly with `Rscript`. Without SLURM, any step runs as `Rscript R/<script>.R`. Step 35 then processes all patients in one process.

Random seeds are fixed in the config files.
