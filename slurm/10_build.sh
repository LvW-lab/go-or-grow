#!/bin/bash
#SBATCH --job-name=dar_build
#SBATCH --partition=local
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
set -euo pipefail
# `module` may be unavailable in batch jobs: set RSCRIPT=/path/to/Rscript
cd "${GOGROW_ROOT:-$SLURM_SUBMIT_DIR}"   # repository root
RS=${RSCRIPT:-Rscript}
export GOGROW_R="$PWD/R"

# INSPECT=1 reads only the 844 KB metadata and exits (seconds).
# Check the detected columns, then rerun with INSPECT=0.
INSPECT=${INSPECT:-1} $RS "$GOGROW_R/10_darmanis_build.R"
sacct -j "$SLURM_JOB_ID" --format=JobID,JobName,MaxRSS,Elapsed
