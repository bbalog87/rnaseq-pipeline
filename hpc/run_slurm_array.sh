#!/bin/bash
# ---------------------------------------------------------------------------
# Many analyses in parallel: one SLURM array task per config file.
#   ls configs/*.yaml > configs.txt
#   sbatch --array=1-$(wc -l < configs.txt)%10 /path/to/rnaseq-pipeline/hpc/run_slurm_array.sh configs.txt
# Each config writes to results/<config name>; %10 = at most 10 tasks at a time.
# ---------------------------------------------------------------------------
#SBATCH --job-name=rnaseq_array
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=logs/rnaseq_%A_%a.out
#SBATCH --error=logs/rnaseq_%A_%a.err

set -euo pipefail
LIST=${1:?"usage: sbatch --array=1-N run_slurm_array.sh configs.txt"}
CONFIG=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST")
[[ -n "$CONFIG" ]] || { echo "no config on line $SLURM_ARRAY_TASK_ID of $LIST"; exit 1; }
NAME=$(basename "$CONFIG" .yaml)
mkdir -p logs results
# The pipeline folder: $PIPELINE_DIR, else the folder you submitted from (when it holds
# rnaseq_pipeline.R), else <submit folder>/rnaseq-pipeline. SLURM runs a copy of this script,
# so its own location is not known.
SUBMIT_DIR=${SLURM_SUBMIT_DIR:-$PWD}
if [[ -z "${PIPELINE_DIR:-}" ]]; then
  for d in "$SUBMIT_DIR" "$SUBMIT_DIR/rnaseq-pipeline"; do
    [[ -f "$d/rnaseq_pipeline.R" ]] && { PIPELINE_DIR=$d; break; }
  done
fi
[[ -f "${PIPELINE_DIR:-}/hpc/run_slurm.sh" ]] || { echo "pipeline not found; export PIPELINE_DIR=/path/to/rnaseq-pipeline"; exit 1; }
export PIPELINE_DIR
bash "$PIPELINE_DIR/hpc/run_slurm.sh" "$CONFIG" "results/$NAME"
