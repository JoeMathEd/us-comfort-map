#!/bin/bash
#SBATCH --job-name=04_animate_comfort
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#SBATCH --partition=bsudfq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=5
#SBATCH --mem=48G
#SBATCH --time=01:30:00

set -euo pipefail

module purge
module load apptainer/1.2.5
module load ffmpeg/8.0/gcc/12.1.0

REPO_DIR="/bsuhome/${USER}/us-comfort-map"
SIF_IMAGE="/bsuscratch/${USER}/containers/rocker_geospatial.sif"
export R_LIBS_USER="/bsuscratch/${USER}/R_libs"
export APPTAINERENV_R_LIBS_USER="/bsuscratch/${USER}/R_libs"
export OMP_NUM_THREADS=1
export GDAL_NUM_THREADS=1

mkdir -p "${REPO_DIR}/logs"
cd "${REPO_DIR}"

echo "Job ${SLURM_JOB_ID} started on $(hostname) at $(date)"
echo "Working directory: ${PWD} | CPUs: ${SLURM_CPUS_PER_TASK}"

apptainer exec --bind "/bsuhome/${USER}:/bsuhome/${USER},/bsuscratch/${USER}:/bsuscratch/${USER}" --pwd "${REPO_DIR}" "${SIF_IMAGE}" Rscript 04_animate_comfort_maps.R

# Encode staged PNG frames on the host via Borah's ffmpeg 8.0 module if av wasn't used
STAGE_DIR="/bsuscratch/${USER}/us-comfort-map/cache/anim_frames"
if [ -f "${STAGE_DIR}/encode_cmd.txt" ]; then
  echo "Encoding MP4 on host with ffmpeg..."
  bash "${STAGE_DIR}/encode_cmd.txt"
  rm -rf "${STAGE_DIR}"
fi

echo "Job ${SLURM_JOB_ID} finished at $(date)"