#!/bin/bash
#SBATCH --job-name=v208merge
#SBATCH --time=6:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --requeue
# usage: sbatch ... arc_merge_v208.slurm DATASET FIRST_FOLD END_FOLD   (Stage 0: add ENET L2C XGB LST to the old six-expert cache; resumable)
cd "${MOSAIC_ROOT:-${SLURM_SUBMIT_DIR:-.}}"; source venv/bin/activate
export OMP_NUM_THREADS=8 PYTHONUNBUFFERED=1
python -u scripts/expert_cache_v208.py --datasets $1 --first $2 --folds $3 --merge-from artifacts/bench_v206/cache --only ENET L2C XGB LST >> artifacts/bench_v208/arc_merge_$1.log 2>&1
