#!/bin/bash
#SBATCH --job-name=dl_darmanis
#SBATCH --partition=local
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
set -euo pipefail   # NOT `|| true` -- a silent download failure costs hours
# Raw GEO files. The pipeline itself reads the processed gbmseq.org release
# (GBM_metadata.csv, GBM_raw_gene_counts.csv, CNVs/) -- see README.
cd "${GOGROW_ROOT:-$SLURM_SUBMIT_DIR}"
DATA=${GOGROW_DATA:-$PWD/data}/darmanis
mkdir -p "$DATA"
cd "$DATA"

BASE=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE84nnn/GSE84465

wget -nv -O GSE84465_GBM_All_data.csv.gz  "$BASE/suppl/GSE84465_GBM_All_data.csv.gz"
wget -nv -O GSE84465_series_matrix.txt.gz "$BASE/matrix/GSE84465_series_matrix.txt.gz"

ls -lh
echo "counts rows: $(zcat GSE84465_GBM_All_data.csv.gz | wc -l)"
echo "OK"
