#!/bin/bash
#SBATCH --job-name=v220t1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --requeue
# usage: sbatch -M tinkercliffs -A prudenlab -p normal_q --qos=tc_normal_short -t 4:00:00 arc_t1_v220.slurm
# T1 MRNA-only fits (CPU). Done-guard per task.
cd /projects/apruden_lab/sajib_mosaic; source venv/bin/activate
export OMP_NUM_THREADS=4
for t in y_coad_cit y_coad_cptac2 y_stad_acrg y_stad_lauren_acrg y_stad_grade_acrg y_brca_lob_metabric y_lgg_cgga_grade y_lgg_idh_cgga y_lgg_codel_cgga; do
  if [ ! -f artifacts/transfer_v220/$t/COMPLETE ]; then python scripts/transfer_fit_v220.py --mode fit --device cpu --tasks $t >> logs/v220_fit_$t.log 2>&1; fi
done
