#!/bin/bash
# v227 pilot launch (docs/PREREG_v227.md section 11). NOT run by the implementer. Run on tinkercliffs1 after the user agrees. Every job refuses to start unless Freeze 1 is in place.
# CPU rows: 23 jobs of 16 cores (about 25 node-hours). XGB rows: 12 jobs on falcon A30. Then score with: venv/bin/python scripts/score_pilot_v227.py
cd /projects/apruden_lab/sajib_mosaic
sbatch -M tinkercliffs -A prudenlab -p normal_q --qos=tc_normal_short -t 5:00:00 --array=0-7 scripts/arc_pilot_cpu_v227.slurm p1 8
sbatch -M tinkercliffs -A prudenlab -p normal_q --qos=tc_normal_short -t 5:00:00 --array=0-5 scripts/arc_pilot_cpu_v227.slurm p2s 6
sbatch -M tinkercliffs -A prudenlab -p normal_q --qos=tc_normal_short -t 5:00:00 --array=0-3 scripts/arc_pilot_cpu_v227.slurm p2p 4
sbatch -M tinkercliffs -A prudenlab -p normal_q --qos=tc_normal_short -t 5:00:00 --array=0-3 scripts/arc_pilot_cpu_v227.slurm p3s 4
sbatch -M tinkercliffs -A prudenlab -p normal_q --qos=tc_normal_short -t 5:00:00 --array=0-0 scripts/arc_pilot_cpu_v227.slurm p3p 1
G2="sbatch -M falcon -A prudenlab -p a30_normal_q --qos=fal_a30_normal_short --gres=gpu:a30:1 -t 5:00:00"
$G2 --array=0-3 scripts/arc_pilot_xgb_v227.slurm p1 4 2
$G2 --array=0-2 scripts/arc_pilot_xgb_v227.slurm p2s 3 2
$G2 --array=0-1 scripts/arc_pilot_xgb_v227.slurm p2p 2 2
$G2 --array=0-1 scripts/arc_pilot_xgb_v227.slurm p3s 2 2
$G2 --array=0-0 scripts/arc_pilot_xgb_v227.slurm p3p 1 2
