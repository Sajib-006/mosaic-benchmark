#!/bin/bash
#SBATCH --job-name=v227smoke
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --requeue
# Code check of fit_v227.py on real files, planted u = 0 labels and one permuted label only, niter 2, output in a scratch folder that is deleted after. Nothing is scored.
cd /projects/apruden_lab/sajib_mosaic
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
PY="venv/bin/python -I scripts/fit_v227.py --smoke-out artifacts/v227_smoke --niter 2 --inner-jobs 8"
$PY --mode p2s --only single__BRCA__meth_u000_dense_d0 --max-units 1
$PY --mode p2s --only single__BRCA__meth_u000_dense_d0 --max-units 1 --xgb
$PY --mode p2p --only pooled__all__meth_u000_dense_d0 --max-units 1
$PY --mode p3s --max-units 1
find artifacts/v227_smoke -name "*.pkl" | sort
venv/bin/python -I -c "
import pickle,glob
for f in sorted(glob.glob(\"artifacts/v227_smoke/**/*.pkl\", recursive=True)):
    z=pickle.load(open(f,\"rb\")); print(f.split(\"v227_smoke/\")[1], z[\"group\"], z[\"xgb\"], sorted(z[\"rows\"]), z[\"te\"].shape, z[\"y_te\"].shape, round(z[\"sec\"]))
"
