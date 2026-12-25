#!/bin/bash
#SBATCH --job-name=v227cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --requeue
# usage: sbatch -M tinkercliffs -A prudenlab -p normal_q --qos=tc_normal_short -t 5:00:00 --array=0-(NSHARD-1) arc_pilot_cpu_v227.slurm MODE NSHARD
# CPU rows of a v227 mode. One process per job, 16 inner workers. Unit k of the flat list goes to shard k mod NSHARD. Every unit writes its own file and a finished file is skipped on restart.
# Refuses without the freeze (script guard). No score is printed.
cd /projects/apruden_lab/sajib_mosaic
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
MODE=$1; NSHARD=$2
venv/bin/python -I scripts/fit_v227.py --mode $MODE --job-index $SLURM_ARRAY_TASK_ID --n-jobs $NSHARD --inner-jobs 16 >> logs/v227_${MODE}_cpu_s${SLURM_ARRAY_TASK_ID}.log 2>&1
