#!/usr/bin/env python3
"""v217: build the frozen r_* tasks (docs/PREREG_v217_mechanism_panel.md section 6 step 5). Copy of build_mech_v214.py / build_fresh_v208.py.
Labels: data/mech_v217/cand_labels.csv.gz (written by the label-only check, labels only). Task list: docs/mech_v217/task_list_v217.json (frozen at the freeze commit).
Step 1 (must pass, else stop): rebuild prad and hnsc from the same inputs and compare with the stored sets; rebuild m_hnsc_ccnd1 (a v214 task) and compare with its npz.
Step 2: per task, intersect with the three omics, drop classes < 25, require n >= 150, k >= 2 and the coverage bound of the task's tier (A 0.90, B 0.65), keep columns measured
in >= 90 percent of the cohort, write sets/r_*.npz and the 5 x 5 fold file (bench_data_v193.folds, labels only). A task that fails here is dropped and logged; the fill rule is NOT rerun.
Only labels and feature counts are printed. No model is run.  Usage: build_mech_v217.py [task ...]  (no names = all frozen tasks)"""
import json, sys, datetime
import numpy as np, pandas as pd
sys.path.insert(0, '/mnt/disk/sajibacharjeedip/projects/MOSAIC/scripts')
import check_labels_v214 as C
import build_fresh_v208 as B
import bench_data_v193 as BD
ROOT = BD.ROOT; SETS = B.SETS; DOC = ROOT / 'docs/mech_v217'; TODAY = datetime.date.today().isoformat(); MINCLS, MINN = 25, 150; TIERMIN = {'A': 0.90, 'B': 0.65}
STUDY = {'HNSC': 'hnsc', 'BLCA': 'blca', 'PRAD': 'prad', 'CESC': 'cesc', 'SARC': 'sarc', 'LGG': 'lgg', 'ESCA': 'esca', 'LIHC': 'lihc', 'BRCA': 'brca', 'STAD': 'stad', 'UCEC': 'ucec', 'LUSC': 'lusc',
         'LUAD': 'luad', 'PAAD': 'paad', 'KIRP': 'kirp', 'THCA': 'thca', 'PCPG': 'pcpg'}


def same_as_stored(rna, mir, name, M):
    z = np.load(SETS / f'{name}.npz', allow_pickle=True); ids = list(z['ids']); b = B.blocks(ids, rna, mir, M); ok = True
    for o in ['mrna', 'meth', 'mirna']:
        cols = np.asarray(b[o].columns.astype(str)); c_ok = len(cols) == len(z[f'{o}_cols']) and (cols == z[f'{o}_cols'].astype(str)).all()
        v_ok = c_ok and np.allclose(b[o].to_numpy(np.float32), z[f'{o}_X'], atol=1e-6, equal_nan=True); print(f'  reproduce {name} {o}: columns {"ok" if c_ok else "DIFFER"}, values {"ok" if v_ok else "DIFFER"}', flush=True); ok &= bool(c_ok and v_ok)
    return ok


def main():
    tl = json.loads((DOC / 'task_list_v217_a1.json').read_text()); frozen = {k['task']: k for k in tl['kept']}; only = sys.argv[1:]
    rna, mir = B.omics(); print('omics loaded', rna.shape, mir.shape, flush=True)
    if not B.reproduce(rna, mir): print('REPRODUCTION CHECK FAILED: stop'); sys.exit(1)
    if not same_as_stored(rna, mir, 'm_hnsc_ccnd1', B.meth_from_cache('hnsc')): print('REPRODUCTION CHECK (v214 set) FAILED: stop'); sys.exit(1)
    print('reproduction checks passed', flush=True)
    L = pd.concat([pd.read_csv(ROOT / 'data/mech_v217/cand_labels.csv.gz'), pd.read_csv(ROOT / 'data/mech_v217/cand_labels_a1.csv.gz')]); cancer_of, _ = C.have3(); cache = {}
    import os; SUF = os.environ.get('V217_SUFFIX', ''); REV = os.environ.get('V217_REVERSE') == '1'; cj = SETS / f'counts_mech_v217{SUF}.json'; info = json.loads(cj.read_text()) if cj.exists() else {}
    for name, k in (reversed(list(frozen.items())) if REV else frozen.items()):
        if only and name not in only: continue
        if name in info and not info[name].get('skipped') and (SETS / f'{name}.npz').exists(): print('  already built', name, flush=True); continue
        other = [SETS / f'counts_mech_v217{x}.json' for x in ('', '_b') if x != SUF]
        if any(o.exists() and name in json.loads(o.read_text()) for o in other): print('  built by the other process', name, flush=True); continue   # done-guard between the two build processes
        s = L[L.task == name].set_index('patient').label.astype(str); s = s[~s.index.duplicated()]
        s = s[s.index.isin(set(cancer_of.index[cancer_of == k['cancer']]))]; lab0 = len(s); study = STUDY[k['cancer']]
        if study not in cache: cache[study] = B.meth_from_cache(study)
        M = cache[study]; have = set(rna.index) & set(mir.index) & set(M.index); cov = sum(p in have for p in s.index) / max(lab0, 1)
        s = s[[p in have for p in s.index]]; vc = s.value_counts(); dropped = vc[vc < MINCLS].to_dict(); s = s[s.isin(vc[vc >= MINCLS].index)]; ids = sorted(s.index); kk = s.nunique()
        if cov < TIERMIN[k['tier']] or len(ids) < MINN or kk < 2:
            print(f'  SKIP {name}: coverage {cov:.3f} (tier {k["tier"]}), n {len(ids)}, k {kk}', flush=True); info[name] = {'skipped': True, 'coverage': cov, 'n': len(ids), 'k': kk}; continue
        b = B.blocks(ids, rna, mir, M); y = s.loc[ids].to_numpy().astype(str)
        np.savez_compressed(SETS / f'{name}.npz', ids=np.asarray(ids), y=y, **{f'{o}_X': v.to_numpy(np.float32) for o, v in b.items()}, **{f'{o}_cols': np.asarray(v.columns.astype(str)) for o, v in b.items()})
        BD.folds(name, y)
        info[name] = {'n': len(ids), 'k': int(kk), 'class': k['class'], 'tier': k['tier'], 'classes': s.loc[ids].value_counts().to_dict(), 'dropped_classes_lt25': dropped, 'coverage_all3': round(cov, 3), 'features': {o: int(v.shape[1]) for o, v in b.items()}}
        print(name, json.dumps(info[name], default=int), flush=True)
        cj.write_text(json.dumps(info, indent=2, default=int)); (DOC / f'counts_mech_v217{SUF}.json').write_text(json.dumps(info, indent=2, default=int))
    cj.write_text(json.dumps(info, indent=2, default=int)); (DOC / f'counts_mech_v217{SUF}.json').write_text(json.dumps(info, indent=2, default=int))


if __name__ == '__main__':
    main()
