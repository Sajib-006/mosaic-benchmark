#!/bin/bash
#SBATCH --job-name=v222
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --requeue
# v222 standard analyses on tinkercliffs CPU (docs/PREREG_v222_standard.md). One array element = one task. Done guards per fold inside the scripts; a task whose set is missing on ARC exits at once.
# usage: sbatch -M tinkercliffs -A YOUR_ACCOUNT -p normal_q --qos=tc_normal_short -t 5:00:00 --array=0-17 arc_v222.slurm curves
#        parts: curves | testtime | allpat | diablo | shuffle | diablotest      (task list = scripts/v222_tasks_<part>.txt, one name per line)
cd "${MOSAIC_ROOT:-${SLURM_SUBMIT_DIR:-.}}"; source venv/bin/activate
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
PART=$1; T=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" scripts/v222_tasks_${PART}.txt); mkdir -p logs/v222
[ -z "$T" ] && exit 0
SET=data/raw/bench_v192/sets/$T.npz
if [ ! -f "$SET" ] && { [ "$T" != "brca" ] && [ "$T" != "rosmap" ] || [ ! -d data/raw/mogonet_v178/MOGONET/${T^^} ]; }; then echo "set $T missing on ARC" >> logs/v222/missing_sets.log; exit 0; fi
case $PART in
  curves)   python scripts/curves_v222.py --task $T --folds 10 >> logs/v222/curves_$T.log 2>&1 ;;
  testtime) python scripts/missing_v222.py --task $T --mode testtime --folds 5 >> logs/v222/testtime_$T.log 2>&1 ;;
  allpat)   python scripts/missing_v222.py --task $T --mode allpat --folds 10 >> logs/v222/allpat_$T.log 2>&1 ;;
  shuffle)  python scripts/curves_v222.py --task $T --folds 3 --sizes 0.25 --shuffle-control >> logs/v222/shuffle_$T.log 2>&1 ;;
  diablotest) for m in R R/4.4.1 R/4.3.2 R/4.3.1 R/4.2.2; do module load $m 2>/dev/null && break; done; export R_LIBS_USER=$PWD/Rlib; venv/bin/python scripts/diablo_v222.py --task ucec --folds 3 --shuffle-control >> logs/v222/diablotest.log 2>&1 && venv/bin/python -c "import pandas as pd,sys;d=pd.read_csv('artifacts/diablo_v222/shuffle_control/ucec/folds.csv');ok=abs(d.f1_macro.mean()-d.f1_chance.mean())<=0.05 and len(d)==3 and (d.status=='ok').all();print(d[['fold','f1_macro','f1_chance','status']]);sys.exit(0 if ok else 1)" >> logs/v222/diablotest.log 2>&1 ;;
  diablo)   for m in R R/4.4.1 R/4.3.2 R/4.3.1 R/4.2.2; do module load $m 2>/dev/null && break; done; export R_LIBS_USER=$PWD/Rlib; venv/bin/python scripts/diablo_v222.py --task $T --folds 10 >> logs/v222/diablo_$T.log 2>&1 ;;
esac
