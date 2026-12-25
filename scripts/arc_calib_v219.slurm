#!/bin/bash
#SBATCH --job-name=v219calib
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
# usage: sbatch -M tinkercliffs -A YOUR_ACCOUNT -p normal_q --qos=tc_normal_short -t 2:00:00 arc_calib_v219.slurm
# A4 calibration (docs/PREREG_v219.md 2.5): draws classes and genes, bisects strengths, runs the unit tests, writes artifacts/spike_v219/plant_spec.json
cd "${MOSAIC_ROOT:-${SLURM_SUBMIT_DIR:-.}}"; source venv/bin/activate
export OMP_NUM_THREADS=4
python scripts/spike_v219.py --calibrate >> logs/v219_calibrate.log 2>&1
