#!/bin/bash
#SBATCH --job-name=dar_analysis
#SBATCH --partition=local
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
set -euo pipefail
cd "${GOGROW_ROOT:-$SLURM_SUBMIT_DIR}"   # repository root
RS=${RSCRIPT:-Rscript}
export GOGROW_R="$PWD/R"
$RS "$GOGROW_R/13_darmanis_scores.R"
$RS "$GOGROW_R/14_darmanis_h1.R"
$RS "$GOGROW_R/15_darmanis_h2.R"
sacct -j "$SLURM_JOB_ID" --format=JobID,JobName,MaxRSS,Elapsed
