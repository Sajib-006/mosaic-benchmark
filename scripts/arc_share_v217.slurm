#!/bin/bash
#SBATCH --job-name=v217share
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --requeue
# usage: sbatch -M tinkercliffs -A YOUR_ACCOUNT -p normal_q --qos=tc_normal_short -t 8:00:00 arc_share_v217.slurm "task1 task2 ..."
cd "${MOSAIC_ROOT:-${SLURM_SUBMIT_DIR:-.}}"; source venv/bin/activate
export OMP_NUM_THREADS=4
for t in $1; do
  [ -f artifacts/share_v217/share_$t.csv ] && continue
  [ -f artifacts/share_v217/_cache/$t.npz ] || python scripts/share_prep_v217.py $t >> logs/v217_share_$t.log 2>&1
  python scripts/share_v217.py $t >> logs/v217_share_$t.log 2>&1
done
