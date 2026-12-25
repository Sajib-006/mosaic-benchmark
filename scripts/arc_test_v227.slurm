#!/bin/bash
#SBATCH --job-name=v227test
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --requeue
cd /projects/apruden_lab/sajib_mosaic
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
venv/bin/python scripts/test_v227.py /projects/apruden_lab/sajib_mosaic
