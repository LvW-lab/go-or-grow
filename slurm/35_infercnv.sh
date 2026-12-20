#!/bin/bash
#SBATCH --job-name=sch_cnv
#SBATCH --partition=local
#SBATCH --array=1-5
#SBATCH --cpus-per-task=12
#SBATCH --mem=48G
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
set -euo pipefail
cd "${GOGROW_ROOT:-$SLURM_SUBMIT_DIR}"   # repository root
RS=${RSCRIPT:-Rscript}
export GOGROW_R="$PWD/R"
$RS "$GOGROW_R/35_infercnv.R"
sacct -j "$SLURM_JOB_ID" --format=JobID,MaxRSS,Elapsed
