#!/bin/bash
#SBATCH --job-name=v228prep
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --requeue
# usage: sbatch -M tinkercliffs -A prudenlab -p normal_q --qos=tc_normal_short -t 3:00:00 scripts/arc_prep_v228.slurm
# Step 0 of v228: planted labels, fold files, K6. Skips a step whose output exists. Labels and ids only.
cd /projects/apruden_lab/sajib_mosaic
export OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16
[ -f docs/v228/planted_v228.json ] || venv/bin/python scripts/planted_v228.py /projects/apruden_lab/sajib_mosaic
[ -f docs/v228/fold_hashes_v228.json ] || venv/bin/python scripts/folds_v228.py /projects/apruden_lab/sajib_mosaic
[ -f docs/v228/k6_tcga_v228.json ] || venv/bin/python scripts/k6_v228.py /projects/apruden_lab/sajib_mosaic
