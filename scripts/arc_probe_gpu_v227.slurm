#!/bin/bash
#SBATCH --job-name=v227gpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --requeue
# usage: sbatch -M falcon -A prudenlab -p a30_normal_q --qos=fal_a30_normal_short --gres=gpu:a30:1 -t 3:00:00 arc_probe_gpu_v227.slurm
# A30 timing of the XGB rows and one TabPFN-Wide fit (probe_gpu_v227.py). Done-guard per task file. No score is computed.
cd /projects/apruden_lab/sajib_mosaic
export OMP_NUM_THREADS=4
venv/bin/python -I scripts/probe_gpu_v227.py /projects/apruden_lab/sajib_mosaic 8400
