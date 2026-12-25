#!/bin/bash
#SBATCH --job-name=v227probe
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=120G
#SBATCH --requeue
#SBATCH --array=0-9
cd /projects/apruden_lab/sajib_mosaic
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
venv/bin/python scripts/probe_v227.py /projects/apruden_lab/sajib_mosaic $SLURM_ARRAY_TASK_ID
