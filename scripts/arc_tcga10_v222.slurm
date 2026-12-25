#!/bin/bash
#SBATCH --job-name=v222tcga10
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --requeue
# usage: sbatch -A <account> -M falcon -p a30_normal_q --gres=gpu:a30:1 --qos=fal_a30_normal_short -t 5:00:00 arc_tcga10_v222.slurm "set1 set2 ..."
# TCGA 10-fold scores of the new sets (S8), code and device as v217 (arc_mech_v217.slurm). Resumable per fold; COMPLETE marker skips the simple run.
cd /projects/apruden_lab/sajib_mosaic; source venv/bin/activate
export OMP_NUM_THREADS=8
for t in $1; do
  if [ ! -f artifacts/bench_v193/simple/$t/COMPLETE ]; then python scripts/run_simple_baselines_v193.py --dataset $t --device cuda --max-folds 10 >> logs/v222_tcga10_$t.log 2>&1; fi
  python scripts/pilot_harness_v204.py --method mrna_only_lr --datasets $t --folds 10 >> logs/v222_tcga10_mrna_$t.log 2>&1
done
