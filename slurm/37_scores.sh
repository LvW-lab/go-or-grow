#!/bin/bash
#SBATCH --job-name=sch_scores
#SBATCH --partition=local
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
set -euo pipefail
cd "${GOGROW_ROOT:-$SLURM_SUBMIT_DIR}"   # repository root
RS=${RSCRIPT:-Rscript}
export GOGROW_R="$PWD/R"
$RS "$GOGROW_R/37_scores.R"
sacct -j "$SLURM_JOB_ID" --format=JobID,MaxRSS,Elapsed
