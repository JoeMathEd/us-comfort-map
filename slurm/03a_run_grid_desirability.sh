#!/bin/bash
#SBATCH --job-name=03a_seasons
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#SBATCH --partition=bsudfq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=5
#SBATCH --mem=32G
#SBATCH --time=01:30:00

set -euo pipefail

module purge
module load apptainer/1.2.5

REPO_DIR="/bsuhome/${USER}/us-comfort-map"
SIF_IMAGE="/bsuscratch/${USER}/containers/rocker_geospatial.sif"
export R_LIBS_USER="/bsuscratch/${USER}/R_libs"
export APPTAINERENV_R_LIBS="/bsuscratch/${USER}/R_libs"d
export OMP_NUM_THREADS=1
export GDAL_NUM_THREADS="${SLURM_CPUS_PER_TASK}"

mkdir -p "${REPO_DIR}/logs"
cd "${REPO_DIR}"

echo "Job ${SLURM_JOB_ID} started on $(hostname) at $(date)"
echo "Working directory: ${PWD} | CPUs: ${SLURM_CPUS_PER_TASK}"

apptainer exec --bind "/bsuhome/${USER}:/bsuhome/${USER},/bsuscratch/${USER}:/bsuscratch/${USER}" --pwd "${REPO_DIR}" "${SIF_IMAGE}" Rscript 03a_run_grid_desirability.R

echo "Job ${SLURM_JOB_ID} finished at $(date)"