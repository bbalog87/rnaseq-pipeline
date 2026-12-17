#!/bin/bash
# ---------------------------------------------------------------------------
# rnaseq_pipeline on a SLURM cluster: one analysis per job.
# Submit from your project folder, with the same options as on the command line:
#   sbatch /path/to/rnaseq-pipeline/hpc/run_slurm.sh --counts data/counts.tsv.gz --samples data/samples.csv \
#     --group tissue --reference Normal --test Tumor --outdir results_my_project
# or, optionally, with a configuration file and an output folder:
#   sbatch /path/to/rnaseq-pipeline/hpc/run_slurm.sh my_project.yaml results_my_project
# Set PIPELINE_DIR=/path/to/rnaseq-pipeline (export before sbatch) unless you submit from
# the repository folder or from its parent folder.
# Adapt the #SBATCH lines (partition, account, time, memory) to your cluster.
# ---------------------------------------------------------------------------
#SBATCH --job-name=rnaseq_pipeline
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=logs/rnaseq_pipeline_%j.out
#SBATCH --error=logs/rnaseq_pipeline_%j.err
##SBATCH --partition=standard
##SBATCH --account=my_account

set -euo pipefail
USAGE="usage: sbatch run_slurm.sh [pipeline options]   or   sbatch run_slurm.sh CONFIG.yaml OUTDIR [more options]"
[[ $# -gt 0 ]] || { echo "$USAGE"; exit 1; }
ARGS=()
if [[ "$1" == *.yaml || "$1" == *.yml ]]; then      # optional form: a configuration file and an output folder
  [[ $# -ge 2 ]] || { echo "$USAGE"; exit 1; }
  ARGS=(--config "$1" --outdir "$2"); shift 2
fi
ARGS+=("$@")
# The pipeline folder: $PIPELINE_DIR, else the folder you submitted from (when it holds
# rnaseq_pipeline.R), else <submit folder>/rnaseq-pipeline. SLURM runs a copy of this script,
# so its own location is not known.
SUBMIT_DIR=${SLURM_SUBMIT_DIR:-$PWD}
if [[ -z "${PIPELINE_DIR:-}" ]]; then
  for d in "$SUBMIT_DIR" "$SUBMIT_DIR/rnaseq-pipeline"; do
    [[ -f "$d/rnaseq_pipeline.R" ]] && { PIPELINE_DIR=$d; break; }
  done
fi
SIF=${SIF:-""}                      # e.g. export SIF=/path/to/rnaseq-pipeline.sif before sbatch
if [[ -z "$SIF" ]]; then
  [[ -f "${PIPELINE_DIR:-}/rnaseq_pipeline.R" ]] || { echo "rnaseq_pipeline.R not found; export PIPELINE_DIR=/path/to/rnaseq-pipeline"; exit 1; }
fi
mkdir -p logs

# Choose ONE way to provide R and the packages:
#  (a) an Apptainer/Singularity image (recommended: identical software on every node)
#  (b) a conda environment created from container/environment.yml
#  (c) an R module of the cluster with the packages installed
if [[ -n "$SIF" ]]; then
  RUN=(apptainer exec --bind "$PWD" "$SIF" Rscript /opt/rnaseq-pipeline/rnaseq_pipeline.R)
elif [[ -n "${CONDA_ENV:-}" ]]; then
  # shellcheck source=/dev/null
  source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate "$CONDA_ENV"
  RUN=(Rscript "$PIPELINE_DIR/rnaseq_pipeline.R")
else
  module load R 2>/dev/null || true # adapt: module load R/4.4.x
  RUN=(Rscript "$PIPELINE_DIR/rnaseq_pipeline.R")
fi

echo "Job ${SLURM_JOB_ID:-} on $(hostname), ${SLURM_CPUS_PER_TASK:-?} CPUs, options: ${ARGS[*]}"
# --threads 0 (default) uses $SLURM_CPUS_PER_TASK automatically
"${RUN[@]}" "${ARGS[@]}"
