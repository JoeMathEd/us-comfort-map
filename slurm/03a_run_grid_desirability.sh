#!/bin/bash
#SBATCH --job-name=comfort_04a_seasons
#SBATCH --output=/bsuscratch/%u/us-comfort-map/logs/%x_%j.out
#SBATCH --error=/bsuscratch/%u/us-comfort-map/logs/%x_%j.err
#SBATCH --partition=bsudfq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=03:00:00

set -euo pipefail

SCRATCH_DIR="/bsuscratch/${USER}/us-comfort-map"
SIF_IMAGE="/bsuscratch/${USER}/containers/rocker_geospatial.sif"

mkdir -p "${SCRATCH_DIR}/logs"
cd "${SCRATCH_DIR}"

echo "Job ${SLURM_JOB_ID} started on $(hostname) at $(date)"
echo "Working directory: ${PWD} | CPUs: ${SLURM_CPUS_PER_TASK}"

apptainer exec --bind "/bsuscratch/${USER}:/bsuscratch/${USER}" --pwd "${SCRATCH_DIR}" "${SIF_IMAGE}" Rscript 04a_run_grid_desirability.R

echo "Job ${SLURM_JOB_ID} finished at $(date)"