#!/bin/bash
#SBATCH --job-name=v220harm
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --requeue
# usage: sbatch -M tinkercliffs -A prudenlab -p normal_q --qos=tc_normal_short -t 6:00:00 arc_harm_v220.slurm "cohort1 cohort2"   (no argument = final pass that writes hashes and the report)
# Label-free harmonisation. Resumable: finished (cohort, set) files are skipped by the script.
cd /projects/apruden_lab/sajib_mosaic; source venv/bin/activate
export OMP_NUM_THREADS=8
if [ ! -f data/transfer_v220/raw/DOWNLOAD_COMPLETE ]; then echo "download not complete"; exit 1; fi
python scripts/harmonise_transfer_v220.py /projects/apruden_lab/sajib_mosaic $1 >> logs/v220_harm_${1// /_}.log 2>&1
