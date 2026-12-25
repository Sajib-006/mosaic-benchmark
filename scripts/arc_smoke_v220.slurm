#!/bin/bash
#SBATCH --job-name=v220smoke
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --requeue
# usage: sbatch -M tinkercliffs -A YOUR_ACCOUNT -p normal_q --qos=tc_normal_short -t 3:00:00 arc_smoke_v220.slurm
# Code smoke on the smallest T3 set (CPU, TCGA rows stand in for outside rows; writes only artifacts/transfer_v220_smoke). Not a transfer fit.
cd "${MOSAIC_ROOT:-${SLURM_SUBMIT_DIR:-.}}"; source venv/bin/activate
export OMP_NUM_THREADS=8
python scripts/smoke_prep_v220.py ${MOSAIC_ROOT:-.} x_paad_cdkn2a >> logs/v220_smoke.log 2>&1
python scripts/transfer_fit_v220.py --mode fit --smoke --device cpu --tasks x_paad_cdkn2a >> logs/v220_smoke.log 2>&1
