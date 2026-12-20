#!/bin/bash
#SBATCH --job-name=sch_final
#SBATCH --partition=local
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
set -euo pipefail
cd "${GOGROW_ROOT:-$SLURM_SUBMIT_DIR}"   # repository root
RS=${RSCRIPT:-Rscript}
export GOGROW_R="$PWD/R"
$RS "$GOGROW_R/45_final_analysis.R"
sacct -j "$SLURM_JOB_ID" --format=JobID,MaxRSS,Elapsed
