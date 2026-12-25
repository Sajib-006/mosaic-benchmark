#!/bin/bash
#SBATCH --job-name=v227a1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --requeue
# usage: sbatch -M tinkercliffs -A prudenlab -p normal_q --qos=tc_normal_short -t 4:00:00 arc_a1_v227.slurm
# Amendment A1: rebuild the TCGA planted labels (single-cancer ridge refit inside each cancer), then K6 on TCGA and on CPTAC with the same thresholds. Done-guards on every step.
cd /projects/apruden_lab/sajib_mosaic
export OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16
PY=venv/bin/python; R=/projects/apruden_lab/sajib_mosaic
grep -q single_cancer_ridge docs/v227/planted_tcga_v227.json || $PY scripts/planted_v227.py $R tcga
[ docs/v227/k6_tcga_v227.json -nt docs/v227/planted_tcga_v227.json ] || $PY scripts/k6_v227.py $R tcga
[ -f docs/v227/k6_cptac_A1_done ] || { $PY scripts/k6_v227.py $R cptac && touch docs/v227/k6_cptac_A1_done; }
