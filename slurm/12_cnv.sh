#!/bin/bash
#SBATCH --job-name=dar_cnv
#SBATCH --partition=local
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
set -euo pipefail
cd "${GOGROW_ROOT:-$SLURM_SUBMIT_DIR}"   # repository root
RS=${RSCRIPT:-Rscript}
export GOGROW_R="$PWD/R"
$RS "$GOGROW_R/12_darmanis_cnv.R"
sacct -j "$SLURM_JOB_ID" --format=JobID,MaxRSS,Elapsed
