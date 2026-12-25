#!/bin/bash
#SBATCH --job-name=v222repro
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --requeue
# usage: sbatch -A <account> -M falcon -p a30_normal_q --gres=gpu:a30:1 --qos=fal_a30_normal_short -t 5:00:00 arc_repro_v222.slurm "task1 task2 ..."
# Reproduction check on TCGA fold 0 (two full runs and one shared-feature run). Done-guard per task (artifacts/transfer_v222/repro/<task>.json).
cd /projects/apruden_lab/sajib_mosaic; source venv/bin/activate
export OMP_NUM_THREADS=8
for t in $1; do python scripts/transfer_fit_v222.py --mode repro --device cuda --tasks $t >> logs/v222_repro_$t.log 2>&1; done
