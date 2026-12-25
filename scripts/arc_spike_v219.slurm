#!/bin/bash
#SBATCH --job-name=v219spike
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --requeue
# usage: sbatch -A <account> -M falcon -p a30_normal_q --gres=gpu:a30:1 --qos=fal_a30_normal_short -t 5:00:00 arc_spike_v219.slurm "s_task1 s_task2 ..."
# A4 spike-in rows (docs/PREREG_v219.md section 2). The synthetic data is planted in memory by scripts/spike_v219.py (called from bench_data_v193.load).
# Resumable: both scripts skip finished folds (folds.csv); a COMPLETE marker skips the whole simple run; a finished mRNA-only run (6 lines in folds.csv) is skipped.
cd /projects/apruden_lab/sajib_mosaic; source venv/bin/activate
export OMP_NUM_THREADS=8
for t in $1; do
  if [ ! -f artifacts/bench_v193/simple/$t/COMPLETE ]; then python scripts/run_simple_baselines_v193.py --dataset $t --device cuda --max-folds 5 >> logs/v219_$t.log 2>&1; fi
  n=$(wc -l < artifacts/bench_v204/mrna_only_lr/$t/folds.csv 2>/dev/null || echo 0)
  if [ "$n" -lt 6 ]; then python scripts/pilot_harness_v204.py --method mrna_only_lr --datasets $t --folds 5 >> logs/v219_mrna_$t.log 2>&1; fi
done
