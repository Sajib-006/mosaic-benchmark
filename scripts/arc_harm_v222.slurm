#!/bin/bash
#SBATCH --job-name=v222harm
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --requeue
# usage: sbatch -M tinkercliffs -A prudenlab -p normal_q --qos=tc_normal_short -t 6:00:00 arc_harm_v222.slurm "cohort1 cohort2"   (no argument = final pass that writes hashes and the report)
# Label-free harmonisation. Resumable: finished (cohort, set) files are skipped by the script.
cd /projects/apruden_lab/sajib_mosaic; source venv/bin/activate
export OMP_NUM_THREADS=8
for c in $1; do if [ ! -f data/transfer_v222/raw/$c.COMPLETE ] && [ ! -f data/transfer_v222/raw/$c.V220 ]; then echo "download of $c not complete"; exit 1; fi; done
python scripts/harmonise_transfer_v222.py /projects/apruden_lab/sajib_mosaic $1 >> logs/v222_harm_${1// /_}.log 2>&1
