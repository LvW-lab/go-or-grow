#!/bin/bash
#SBATCH --job-name=dar_annot
#SBATCH --partition=local
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
set -euo pipefail
cd "${GOGROW_ROOT:-$SLURM_SUBMIT_DIR}"   # repository root
RS=${RSCRIPT:-Rscript}
export GOGROW_R="$PWD/R"
$RS "$GOGROW_R/09_darmanis_annotation.R"
