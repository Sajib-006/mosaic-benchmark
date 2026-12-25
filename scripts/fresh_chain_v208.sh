#!/bin/bash
# v208 chain for ONE fresh set F (docs/PLAN_v208_fresh_benchmark.md): simple baselines, MMDynamics, CMGL, then the 10-expert cache in blind mode.
# Baseline stdout (which prints fold scores) goes to /dev/null: no F score is printed anywhere before the freeze is committed. Resumable.
# usage: ROOT=<project root> PY=<python> fresh_chain_v208.sh SET
set -u
d=$1; cd $ROOT; export PYTHONUNBUFFERED=1; mkdir -p artifacts/bench_v208/logs_F; L=artifacts/bench_v208/logs_F
$PY -u scripts/run_simple_baselines_v193.py --dataset $d --device cuda --max-folds 10 > /dev/null 2>> $L/simple_$d.err
$PY -u scripts/run_deep_baselines_v193.py --method mmdynamics --dataset $d --max-folds 10 > /dev/null 2>> $L/mmdyn_$d.err
$PY -u scripts/run_deep_baselines_v193.py --method cmgl --dataset $d --max-folds 10 > /dev/null 2>> $L/cmgl_$d.err
$PY -u scripts/expert_cache_v208.py --datasets $d --folds 10 --blind >> $L/cache_$d.log 2>> $L/cache_$d.err
echo "chain done $d $(date)" >> $L/chain_$d.log
