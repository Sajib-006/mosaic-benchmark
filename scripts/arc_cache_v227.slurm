#!/bin/bash
#SBATCH --job-name=v227cache
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --requeue
cd /projects/apruden_lab/sajib_mosaic
[ -f docs/v227/cache_manifest_v227.json ] && { echo already done; exit 0; }
venv/bin/python scripts/build_cache_v227.py /projects/apruden_lab/sajib_mosaic
