#!/bin/bash
#SBATCH --job-name=v222d
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --requeue
# v222 analysis 1 deep rows (MMDynamics, TabPFN-Wide, CMGL) on one GPU card type. Resumable (done guard per task, size, fold, method).
# usage: sbatch -M falcon -A <acct> -p <queue> --gres=gpu:<card>:1 --qos=<qos> -t 8:00:00 arc_deep_v222.slurm "kipan lgg"
cd /projects/apruden_lab/sajib_mosaic; source venvs/bench193/bin/activate 2>/dev/null || source venv/bin/activate
export OMP_NUM_THREADS=4; mkdir -p logs/v222
for t in $1; do python scripts/curves_v222.py --task $t --deep --folds 10 --methods mmdynamics tabpfnwide cmgl >> logs/v222/deep_$t.log 2>&1; done
