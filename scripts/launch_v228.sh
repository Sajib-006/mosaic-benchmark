#!/bin/bash
# v228 launch (docs/PREREG_v228.md). Run on tinkercliffs1 after Freeze 1. Every job refuses to start unless FREEZE_v228 is in place. Done-guards per unit file, --requeue set in the slurm files.
# Queue check 2026-12-22 (logs/gpu_queue_checks.md): falcon a30_normal_q, wait 0.0 h for plantsinglecell, computeomics, genefunc, YOUR_ACCOUNT. GPU jobs spread over three accounts.
cd "${MOSAIC_ROOT:-${SLURM_SUBMIT_DIR:-.}}"; mkdir -p logs
C="sbatch -M tinkercliffs -A YOUR_ACCOUNT -p normal_q --qos=tc_normal_short -t 5:00:00 --requeue"
$C --array=0-11 scripts/arc_cpu_v228.slurm real 12
$C --array=0-19 scripts/arc_cpu_v228.slurm planted 20
$C --array=0-1 scripts/arc_cpu_v228.slurm k4 2
G="sbatch -M falcon -p a30_normal_q --qos=fal_a30_normal_short --gres=gpu:a30:1 -t 5:00:00 --requeue"
$G -A plantsinglecell --array=0-3 scripts/arc_xgb_v228.slurm real 4 2
$G -A plantsinglecell --array=0-1 scripts/arc_xgb_v228.slurm planted 6 2
$G -A computeomics --array=2-3 scripts/arc_xgb_v228.slurm planted 6 2
$G -A YOUR_ACCOUNT --array=4-5 scripts/arc_xgb_v228.slurm planted 6 2
$G -A computeomics --array=0-0 scripts/arc_xgb_v228.slurm k4 1 2
