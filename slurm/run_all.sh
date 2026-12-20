#!/bin/bash
# Chain the pipeline with real dependencies.
#
# Submitting 10-13 in one go without --dependency means they all start at once,
# each reading an .rds the previous step has not written yet. afterok also
# stops the chain on the first failure instead of running four more jobs
# against a stale cache.
#
#   bash slurm/run_all.sh
set -euo pipefail
cd "$(dirname "$0")/."
mkdir -p logs

J10=$(sbatch --parsable --export=ALL,INSPECT=0 slurm/10_build.sh)
J11=$(sbatch --parsable --dependency=afterok:$J10 slurm/11_qc.sh)
# 12b (published CNV vectors, minutes) instead of 12 (inferCNV, ~an hour).
# Set CNV_STEP=infercnv to use our own run instead.
if [ "${CNV_STEP:-published}" = "published" ]; then
  J12=$(sbatch --parsable --dependency=afterok:$J11 slurm/12b_published_cnv.sh)
else
  J12=$(sbatch --parsable --dependency=afterok:$J11 slurm/12_cnv.sh)
fi
J13=$(sbatch --parsable --dependency=afterok:$J12 slurm/13_analysis.sh)

echo "build=$J10  qc=$J11  cnv=$J12  analysis=$J13"
squeue -u "$USER" -o "%.8i %.12j %.10T %.20E"
