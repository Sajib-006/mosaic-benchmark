#!/bin/bash
#SBATCH --job-name=v227score
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
cd "${MOSAIC_ROOT:-${SLURM_SUBMIT_DIR:-.}}"
export OMP_NUM_THREADS=2
venv/bin/python -I scripts/score_pilot_v227.py
