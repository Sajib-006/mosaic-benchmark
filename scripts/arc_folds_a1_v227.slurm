#!/bin/bash
#SBATCH --job-name=v227fold
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --requeue
# A1: rebuild the folds, subsample orders and shuffle-label permutations after the single-cancer planted labels changed. Done-guard: skipped if the fold hash file is newer than the planted labels.
cd /projects/apruden_lab/sajib_mosaic
PY=venv/bin/python; R=/projects/apruden_lab/sajib_mosaic
[ docs/v227/fold_hashes_v227.json -nt docs/v227/planted_tcga_v227.json ] || $PY scripts/folds_v227.py $R
[ docs/v227/permutation_hashes_v227.json -nt docs/v227/planted_tcga_v227.json ] || $PY scripts/perms_v227.py $R
