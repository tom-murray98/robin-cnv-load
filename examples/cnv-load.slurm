#!/usr/bin/env bash
#SBATCH --job-name=cnv_load
#SBATCH --cpus-per-task=3
#SBATCH --mem=24G
#SBATCH --time=24:00:00
#SBATCH --output=cnv_load_%j.out
#SBATCH --error=cnv_load_%j.err
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLCONFIGDIR="${TMPDIR:-/tmp}/cnv-load-${SLURM_JOB_ID:-local}"
export PYTHONUNBUFFERED=1
# Activate the environment containing cnv-load before submitting.
exec cnv-load "$@" --workers "${SLURM_CPUS_PER_TASK:-3}"
