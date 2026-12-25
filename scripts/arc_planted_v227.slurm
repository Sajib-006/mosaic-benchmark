#!/bin/bash
#SBATCH --job-name=v227plant
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --requeue
cd /projects/apruden_lab/sajib_mosaic
export OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16
[ -f docs/v227/cptac_cache_manifest_v227.json ] || venv/bin/python scripts/build_cache_cptac_v227.py /projects/apruden_lab/sajib_mosaic
[ -f docs/v227/planted_cptac_v227.json ] || venv/bin/python scripts/planted_v227.py /projects/apruden_lab/sajib_mosaic cptac
[ -f docs/v227/planted_tcga_v227.json ] || venv/bin/python scripts/planted_v227.py /projects/apruden_lab/sajib_mosaic tcga
