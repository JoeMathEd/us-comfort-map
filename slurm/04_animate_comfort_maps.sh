#!/bin/bash
#SBATCH --job-name=04_animate_comfort
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#SBATCH --partition=bsudfq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=02:00:00

set -euo pipefail

REPO_DIR="/bsuhome/${USER}/us-comfort-map"
SIF_IMAGE="/bsuscratch/${USER}/containers/rocker_geospatial.sif"
mkdir -p "${REPO_DIR}/logs"
cd "${REPO_DIR}"

echo "Job ${SLURM_JOB_ID} started on $(hostname) at $(date)"
echo "Working directory: ${PWD} | CPUs: ${SLURM_CPUS_PER_TASK}"

apptainer exec --bind "/bsuhome/${USER}:/bsuhome/${USER},/bsuscratch/${USER}:/bsuscratch/${USER}" --pwd "${REPO_DIR}" "${SIF_IMAGE}" Rscript 04_animate_comfort_maps.R

echo "Job ${SLURM_JOB_ID} finished at $(date)"