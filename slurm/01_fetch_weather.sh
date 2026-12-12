#!/bin/bash
#SBATCH --job-name=fetch_comfort_wx
#SBATCH --output=/bsuscratch/%u/us-comfort-map/logs/%x_%j.out
#SBATCH --error=/bsuscratch/%u/us-comfort-map/logs/%x_%j.err
#SBATCH --partition=bsudfq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=12:00:00

set -euo pipefail

SCRATCH_DIR="/bsuscratch/${USER}/us-comfort-map"
SIF_IMAGE="/bsuscratch/${USER}/containers/rocker_geospatial.sif"

mkdir -p "${SCRATCH_DIR}/logs"
cd "${SCRATCH_DIR}"

echo "Job ${SLURM_JOB_ID} started on $(hostname) at $(date)"
echo "Working directory: ${PWD} | CPUs allocated: ${SLURM_CPUS_PER_TASK}"

apptainer exec --bind "/bsuscratch/${USER}:/bsuscratch/${USER}" --pwd "${SCRATCH_DIR}" "${SIF_IMAGE}" Rscript 01_fetch_weather.R

echo "Job ${SLURM_JOB_ID} finished at $(date)"