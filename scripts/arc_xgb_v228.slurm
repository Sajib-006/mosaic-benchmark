#!/bin/bash
#SBATCH --job-name=v228xgb
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=120G
#SBATCH --requeue
# usage: sbatch -M falcon -A prudenlab -p a30_normal_q --qos=fal_a30_normal_short --gres=gpu:a30:1 -t 5:00:00 --array=0-(NSHARD-1) arc_pilot_xgb_v228.slurm MODE NSHARD [WORKERS]
# XGB rows (and the TabPFN-Wide group T) of a v228 mode on cuda. WORKERS processes share the card (default 2). Worker w of shard s takes units (s * WORKERS + w) mod (NSHARD * WORKERS).
# Done-guards per unit file. Refuses without the freeze (script guard). No score is printed.
cd /projects/apruden_lab/sajib_mosaic
export OMP_NUM_THREADS=2
MODE=$1; NSHARD=$2; W=${3:-2}
for w in $(seq 0 $((W-1))); do
  venv/bin/python -I scripts/fit_v228.py --mode $MODE --xgb --device cuda --inner-jobs 1 --job-index $((SLURM_ARRAY_TASK_ID*W+w)) --n-jobs $((NSHARD*W)) >> logs/v228_${MODE}_xgb_s${SLURM_ARRAY_TASK_ID}_w${w}.log 2>&1 &
done
wait
