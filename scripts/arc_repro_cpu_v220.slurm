#!/bin/bash
#SBATCH --job-name=v220reprocpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --requeue
# usage: sbatch -M tinkercliffs -A YOUR_ACCOUNT -p normal_q --qos=tc_normal_short -t 3:00:00 arc_repro_cpu_v220.slurm
# Diagnosis of the two reproduction misses (device and ENET seed), CPU only, output in artifacts/transfer_v220/repro_cpu (not the frozen check).
cd "${MOSAIC_ROOT:-${SLURM_SUBMIT_DIR:-.}}"; source venv/bin/activate
export OMP_NUM_THREADS=8
for t in x_hnsc_grade x_paad_cdkn2a; do python scripts/transfer_fit_v220.py --mode repro --device cpu --tag _cpu --tasks $t >> logs/v220_reprocpu_$t.log 2>&1; done
