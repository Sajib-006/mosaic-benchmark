#!/bin/bash
#SBATCH --job-name=v222rt
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --exclusive
#SBATCH --mem=0
# v222 analysis 3: runtime and memory on an exclusive node, run last on the final code. NODE=cpu (tinkercliffs normal_q) or NODE=gpu (falcon a30, 1 card visible).
# usage: sbatch -M tinkercliffs -A YOUR_ACCOUNT -p normal_q --qos=tc_normal_short -t 6:00:00 --export=ALL,NODE=cpu arc_runtime_v222.slurm
cd "${MOSAIC_ROOT:-${SLURM_SUBMIT_DIR:-.}}"; mkdir -p logs/v222
if [ "$NODE" = "cpu" ]; then source venv/bin/activate; module load R 2>/dev/null; export R_LIBS_USER=$PWD/Rlib OMP_NUM_THREADS=16; taskset -c 0-15 venv/bin/python scripts/runtime_v222.py --node cpu >> logs/v222/runtime_cpu.log 2>&1
else source venvs/bench193/bin/activate 2>/dev/null || source venv/bin/activate; export OMP_NUM_THREADS=8; CUDA_VISIBLE_DEVICES=0 taskset -c 0-7 python scripts/runtime_v222.py --node gpu ${ROWS:+--rows $ROWS} >> logs/v222/runtime_gpu.log 2>&1; fi
