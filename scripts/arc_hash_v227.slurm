#!/bin/bash
#SBATCH --job-name=v227hash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --requeue
cd /projects/apruden_lab/sajib_mosaic
bash scripts/hash_v227.sh /projects/apruden_lab/sajib_mosaic docs/v227/hashes_arc_v227.txt
