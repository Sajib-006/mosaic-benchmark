#!/bin/bash
#SBATCH --job-name=v220repro
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --requeue
# usage: sbatch -A <account> -M falcon -p a30_normal_q --gres=gpu:a30:1 --qos=fal_a30_normal_short -t 6:00:00 arc_repro_v220.slurm "task1 task2 ..."
# Reproduction and feature-intersection check on TCGA fold 0. Done-guard per task (artifacts/transfer_v220/repro/<task>.json).
cd /projects/apruden_lab/sajib_mosaic; source venv/bin/activate
export OMP_NUM_THREADS=8
for i in $(seq 1 40); do [ -f data/transfer_v220/harm/HARMONISE_COMPLETE ] && break; sleep 60; done   # wait up to 40 min for the harmonised files
if [ ! -f data/transfer_v220/harm/HARMONISE_COMPLETE ]; then echo 'harmonisation not complete'; exit 1; fi
for t in $1; do python scripts/transfer_fit_v220.py --mode repro --device cuda --tasks $t >> logs/v220_repro_$t.log 2>&1; done
