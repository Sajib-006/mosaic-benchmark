#!/usr/bin/env python3
"""v222 analysis 4, step 4 (E53): build the new TCGA sets t_* (docs/PREREG_v222_standard.md 5.2). Copy of build_mech_v217.py: same omics, same blocks(), same meth_from_cache(), complete case,
columns kept when measured in at least 90 percent of the set, 5 x 5 fold file from labels only. Labels come from data/transfer_v222/tcga_labels (counts rules already applied).
Step 1 (must pass, else stop): rebuild prad and hnsc and compare with the stored sets. No model is run. Usage: build_tcga_sets_v222.py [set ...]"""
import json, sys
import numpy as np, pandas as pd
sys.path.insert(0, '/mnt/disk/sajibacharjeedip/projects/MOSAIC/scripts')
import build_fresh_v208 as B, bench_data_v193 as BD, tasks_v222 as TK
ROOT = BD.ROOT; SETS = B.SETS; LAB = ROOT / 'data/transfer_v222/tcga_labels'
TL = TK.tasklist(str(ROOT / 'docs/transfer_v222/tasklist_v222.json'))['tasks']; only = sys.argv[1:]
rna, mir = B.omics(); print('omics loaded', rna.shape, mir.shape, flush=True)
if not B.reproduce(rna, mir): print('REPRODUCTION CHECK FAILED: stop'); sys.exit(1)
print('reproduction check passed', flush=True); cache = {}; info = {}
cj = SETS / 'counts_transfer_v222.json'
for sp in TL:
    name = sp['tcga_set']
    if only and name not in only: continue
    if (SETS / f'{name}.npz').exists(): print('  already built', name, flush=True); continue
    study = TK.COHORT[sp['cohort']]['study']
    if study not in cache: cache[study] = B.meth_from_cache(study)
    s = pd.read_csv(LAB / f'{name}.tsv', sep='\t', dtype=str).set_index('patient').label; ids = sorted(s.index); M = cache[study]
    assert set(ids) <= set(rna.index) & set(mir.index) & set(M.index), name
    b = B.blocks(ids, rna, mir, M); y = s.loc[ids].to_numpy().astype(str)
    np.savez_compressed(SETS / f'{name}.npz', ids=np.asarray(ids), y=y, **{f'{o}_X': v.to_numpy(np.float32) for o, v in b.items()}, **{f'{o}_cols': np.asarray(v.columns.astype(str)) for o, v in b.items()})
    BD.folds(name, y)
    info[name] = {'n': len(ids), 'k': int(s.nunique()), 'classes': s.value_counts().to_dict(), 'features': {o: int(v.shape[1]) for o, v in b.items()}}
    print(name, json.dumps(info[name], default=int), flush=True)
    old = json.loads(cj.read_text()) if cj.exists() else {}; old.update(info); cj.write_text(json.dumps(old, indent=2, default=int))
print('BUILD DONE', flush=True)
