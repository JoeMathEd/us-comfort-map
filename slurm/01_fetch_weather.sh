#!/bin/bash
#SBATCH --job-name=fetch_comfort_wx
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#SBATCH --partition=bsudfq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=12:00:00
set -euo pipefail

module purge
module load apptainer/1.2.5

REPO_DIR="/bsuhome/${USER}/us-comfort-map"
SIF_IMAGE="/bsuscratch/${USER}/containers/rocker_geospatial.sif"
export R_LIBS_USER="/bsuscratch/${USER}/R_libs"
export APPTAINERENV_R_LIBS_USER="/bsuscratch/${USER}/R_libs"

mkdir -p "${REPO_DIR}/logs"
cd "${REPO_DIR}"

echo "Job ${SLURM_JOB_ID} started on $(hostname) at $(date)"
apptainer exec --bind "/bsuhome/${USER}:/bsuhome/${USER},/bsuscratch/${USER}:/bsuscratch/${USER}" --pwd "${REPO_DIR}" "${SIF_IMAGE}" Rscript 01_fetch_weather.R
echo "Job ${SLURM_JOB_ID} finished at $(date)"