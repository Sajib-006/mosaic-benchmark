#!/bin/bash
#SBATCH --job-name=v208fresh
#SBATCH --time=6:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --requeue
cd "${MOSAIC_ROOT:-${SLURM_SUBMIT_DIR:-.}}"; source venv/bin/activate
export ROOT=${MOSAIC_ROOT:-.} PY=python OMP_NUM_THREADS=8
bash scripts/fresh_chain_v208.sh $1
