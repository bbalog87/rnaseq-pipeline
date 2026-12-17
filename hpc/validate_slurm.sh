#!/bin/bash
# ---------------------------------------------------------------------------
# Validate rnaseq_pipeline on a SLURM cluster with the three test datasets.
# Submit from the repository folder:
#   sbatch hpc/validate_slurm.sh
#   SIF=/path/rnaseq-pipeline.sif sbatch hpc/validate_slurm.sh     # inside the container
# Result: validation/<date_time>/validation_report.txt (OVERALL: PASS or FAIL)
# ---------------------------------------------------------------------------
#SBATCH --job-name=rnaseq_validate
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=logs/rnaseq_validate_%j.out
#SBATCH --error=logs/rnaseq_validate_%j.err

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
mkdir -p logs
echo "Validation job ${SLURM_JOB_ID:-none} on $(hostname), ${SLURM_CPUS_PER_TASK:-1} CPUs"
if [[ -n "${SIF:-}" ]]; then
  apptainer exec --bind "$PWD" "$SIF" Rscript /opt/rnaseq-pipeline/tests/validate_install.R --threads "${SLURM_CPUS_PER_TASK:-1}" "$@"
else
  module load R 2>/dev/null || true     # adapt: module load R/4.4.x
  Rscript tests/validate_install.R --threads "${SLURM_CPUS_PER_TASK:-1}" "$@"
fi
