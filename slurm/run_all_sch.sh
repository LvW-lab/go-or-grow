#!/bin/bash
# Chained with afterok. 35 is a 5-task array (one patient each); 36 waits for
# the whole array via afterok on the array job id.
#
#   bash slurm/run_all_sch.sh
set -euo pipefail
cd "$(dirname "$0")/."
mkdir -p logs
J33=$(sbatch --parsable slurm/33_gene_order.sh)
J34=$(sbatch --parsable --dependency=afterok:$J33 slurm/34_load_qc.sh)
J35=$(sbatch --parsable --dependency=afterok:$J34 slurm/35_infercnv.sh)
J36=$(sbatch --parsable --dependency=afterok:$J35 slurm/36_malignant_call.sh)
J37=$(sbatch --parsable --dependency=afterok:$J36 slurm/37_scores.sh)
J38=$(sbatch --parsable --dependency=afterok:$J37 slurm/38_h1.sh)
J39=$(sbatch --parsable --dependency=afterok:$J37 slurm/39_h2.sh)
J40=$(sbatch --parsable --dependency=afterok:$J38:$J39 slurm/40_figures.sh)
echo "geneorder=$J33 load=$J34 cnv=$J35 call=$J36 scores=$J37 h1=$J38 h2=$J39 figs=$J40"
squeue -u "$USER" -o "%.10i %.14j %.10T %.24E"
