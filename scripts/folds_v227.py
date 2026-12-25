#!/usr/bin/env python3
"""v227 step 0 item 4 (plan section 5.2): outer folds and nested subsample orders. Labels and ids only. Prints the smallest class count of any subsample.
Arms: pooled TCGA real labels (5 sizes, draws 3,3,2,1,1), pooled TCGA planted (1 draw), single-cancer planted (folds by label, sizes 100 and 240), pooled CPTAC real and planted (100, 300, 800).
Writes data/processed/v227/folds/*.npz and docs/v227/fold_hashes_v227.json. Usage: folds_v227.py ROOT"""
import sys, json, hashlib
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent)); import v227_lib as L
R = Path(sys.argv[1]); PD = R / 'data/processed/v227'; FD = PD / 'folds'; FD.mkdir(exist_ok=True)
pats = np.load(PD / 'patients.npy'); cancer = np.load(PD / 'cancer.npy'); pidx = {p: i for i, p in enumerate(pats)}
TASK = json.loads((R / 'docs/v227/tasklist_v227.json').read_text()); SIZES = (250, 500, 1000, 2000, 4000); DRAWS = {250: 3, 500: 3, 1000: 2, 2000: 1, 4000: 1}
hashes = {}; smallest = {}; checks = {'inside_fold': True, 'nested': True}


def save(name, **arrs):
    f = FD / f'{name}.npz'; np.savez(f, **arrs); hashes[name] = hashlib.sha256(f.read_bytes()).hexdigest()


def build(name, rows, y, strata, sizes, draws, label_index, outer, arm):
    """rows: indices of the label's patients in the arm table. y, strata: arrays over `rows`. outer: list of (tr, te) over the arm table (positions are table rows)."""
    pos = {r: i for i, r in enumerate(rows)}; mins = 1e9; out = {}
    for fi, (tr_all, te_all) in enumerate(outer):
        tr = np.array([r for r in tr_all if r in pos]); te = np.array([r for r in te_all if r in pos])
        yy = np.zeros(len(strata) if False else max(rows) + 1, int); yy[rows] = y; ss = np.empty(max(rows) + 1, object); ss[rows] = strata
        out[f'te_f{fi}'] = te
        for d in range(max(draws.values())):
            order = L.subsample_order(tr, ss, yy, L.order_seed(label_index, d)); out[f'order_f{fi}_d{d}'] = order
            assert set(order) == set(tr); checks['inside_fold'] &= not (set(order) & set(te))
            for n in sizes:
                if d >= draws[n] or n > len(order): continue
                sub = order[:n]; checks['nested'] &= bool(np.array_equal(sub[:max(1, n // 2)], order[:max(1, n // 2)]))
                c = np.bincount(yy[sub], minlength=2); mins = min(mins, int(c.min()))
    smallest[name] = mins; save(name, **out)


# pooled TCGA: one fold file for every label (stratified by cancer type over the whole pool)
outer = L.outer_folds(cancer); save('outer_pooled_tcga', fold=np.concatenate([np.full(len(te), i) for i, (_, te) in enumerate(outer)]), te_rows=np.concatenate([te for _, te in outer]))
for li, t in enumerate(TASK['tasks']):
    d = pd.read_csv(R / f"docs/v227/labels/{t['label']}.tsv", sep='\t'); rows = np.array([pidx[p] for p in d.patient]); build('real_' + t['label'], rows, d.label.values.astype(int), cancer[rows], SIZES, DRAWS, li, outer, 'pooled')
pl = np.load(PD / 'planted_tcga.npz'); names = sorted({k.rsplit('__', 1)[0] for k in pl.files})
for li, nm in enumerate(names):
    rows = pl[nm + '__rows']; y = pl[nm + '__y'].astype(int)
    if nm.startswith('single__'):
        # folds by label inside the cancer; sizes 100 and 240; one order
        o2 = L.outer_folds(y); full = [(rows[a], rows[b]) for a, b in o2]; build('planted_' + nm, rows, y, cancer[rows], (100, 240), {100: 1, 240: 1}, 1000 + li, full, 'single')
    else:
        build('planted_' + nm, rows, y, cancer[rows], SIZES, {n: 1 for n in SIZES}, 1000 + li, outer, 'pooled')
# pooled CPTAC
coh = np.load(PD / 'cptac_cohort.npy'); cp = np.load(PD / 'cptac_patients.npy'); outc = L.outer_folds(coh); save('outer_pooled_cptac', te_rows=np.concatenate([te for _, te in outc]))
plc = np.load(PD / 'planted_cptac.npz'); CS = (100, 300, 800); CD = {100: 2, 300: 1, 800: 1}
for li, nm in enumerate(sorted({k.rsplit('__', 1)[0] for k in plc.files})): build('cptac_planted_' + nm, plc[nm + '__rows'], plc[nm + '__y'].astype(int), coh[plc[nm + '__rows']], CS, CD, 2000 + li, outc, 'cptac')
cidx = {p: i for i, p in enumerate(cp)}; ctask = json.loads((R / 'docs/v225/tasklist_v225.json').read_text())['tasks']; ev = {}
for t in ctask:
    if t['label_kind'] != 'driver': continue
    d = pd.read_csv(R / f"docs/v225/labels/{t['task']}.tsv", sep='\t', dtype=str); ev.setdefault((t['kind'], t['gene']), []).append(d)
rec = json.loads((R / 'docs/v227/cptac_recount_v227.json').read_text())['detail']
for li, (key, ds) in enumerate(sorted(ev.items())):
    nm = f'{key[1]}_{key[0]}'
    if not rec.get(nm, {}).get('passes'): continue
    d = pd.concat(ds); rows = np.array([cidx[p] for p in d.patient if p in cidx]); y = d[d.patient.isin(cidx)].label.eq('pos').astype(int).values
    build('cptac_real_' + nm, rows, y, coh[rows], CS, CD, 3000 + li, outc, 'cptac')
man = {'min_patients_per_class_in_any_subsample': min(smallest.values()), 'smallest_by_set': dict(sorted(smallest.items(), key=lambda kv: kv[1])[:12]), 'checks': checks, 'hashes': hashes}
(R / 'docs/v227/fold_hashes_v227.json').write_text(json.dumps(man, indent=1)); print('smallest class count in any subsample', man['min_patients_per_class_in_any_subsample'], man['smallest_by_set'], checks, len(hashes), 'files', flush=True)
