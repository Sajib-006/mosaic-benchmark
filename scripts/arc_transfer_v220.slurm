#!/bin/bash
#SBATCH --job-name=v220fit
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --requeue
# usage: sbatch -A <account> -M falcon -p a30_normal_q --gres=gpu:a30:1 --qos=fal_a30_normal_short -t 6:00:00 arc_transfer_v220.slurm "task1 task2 ..."
# T3 transfer fits (device cuda for XGB, as v217). Done-guards per row (artifacts/transfer_v220/<task>/<row>.npz) and COMPLETE marker.
cd /projects/apruden_lab/sajib_mosaic; source venv/bin/activate
export OMP_NUM_THREADS=8
for t in $1; do
  if [ ! -f artifacts/transfer_v220/$t/COMPLETE ]; then python scripts/transfer_fit_v220.py --mode fit --device cuda --tasks $t >> logs/v220_fit_$t.log 2>&1; fi
done
