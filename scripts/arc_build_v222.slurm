#!/bin/bash
#SBATCH --job-name=v222build
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=80G
#SBATCH --requeue
# usage: sbatch -M tinkercliffs -A prudenlab -p normal_q --qos=tc_normal_short -t 8:00:00 arc_build_v222.slurm
# Rebuild the 30 TCGA sets on ARC from the public sources (same code as Deepmed2, paths patched in scripts/v222build), then compare every array and every fold file with Deepmed2. Resumable.
cd /projects/apruden_lab/sajib_mosaic; source venv/bin/activate; export OMP_NUM_THREADS=8
python scripts/build_methcache_v222.py /projects/apruden_lab/sajib_mosaic luad lusc kirc ucec stad hnsc paad prad >> logs/v222_build_arc.log 2>&1
python scripts/v222build/build_tcga_sets_v222.py >> logs/v222_build_arc.log 2>&1
python scripts/arrhash_v222.py /projects/apruden_lab/sajib_mosaic compare docs/transfer_v222/set_hashes_v222.json > logs/v222_build_arc_compare.log 2>&1
sha256sum -c docs/transfer_v222/foldsha_v222.txt > logs/v222_build_arc_foldcheck.log 2>&1; tail -2 logs/v222_build_arc_compare.log; grep -c ": OK" logs/v222_build_arc_foldcheck.log
