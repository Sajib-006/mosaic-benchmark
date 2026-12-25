#!/usr/bin/env python3
"""v219: build the one kept Part 1 task n_hnsc_nsd1f (docs/PREREG_v219.md 1.5, 3.1 step 2). Copy of build_mech_v217.py with a fixed one-task list.
Labels: artifacts/bench_v219/nsd1_fresh_labels.csv (patient,label; labels only). Same reproduction checks, same rules (classes < 25 dropped, n >= 150, k >= 2, tier A coverage 0.90).
Only labels and feature counts are printed. No model is run."""
import json, sys, datetime
import numpy as np, pandas as pd
sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parents[1] / 'scripts'))
import check_labels_v214 as C
import build_fresh_v208 as B
import bench_data_v193 as BD
ROOT = BD.ROOT; SETS = B.SETS; DOC = ROOT / 'docs/mech_v219'; MINCLS, MINN = 25, 150; TIERMIN = {'A': 0.90, 'B': 0.65}
KEPT = {'n_hnsc_nsd1f': {'cancer': 'HNSC', 'study': 'hnsc', 'tier': 'A', 'class': 'epigenetic', 'labels': ROOT / 'artifacts/bench_v219/nsd1_fresh_labels.csv'}}


def same_as_stored(rna, mir, name, M):
    z = np.load(SETS / f'{name}.npz', allow_pickle=True); ids = list(z['ids']); b = B.blocks(ids, rna, mir, M); ok = True
    for o in ['mrna', 'meth', 'mirna']:
        cols = np.asarray(b[o].columns.astype(str)); c_ok = len(cols) == len(z[f'{o}_cols']) and (cols == z[f'{o}_cols'].astype(str)).all()
        v_ok = c_ok and np.allclose(b[o].to_numpy(np.float32), z[f'{o}_X'], atol=1e-6, equal_nan=True); print(f'  reproduce {name} {o}: columns {"ok" if c_ok else "DIFFER"}, values {"ok" if v_ok else "DIFFER"}', flush=True); ok &= bool(c_ok and v_ok)
    return ok


def main():
    rna, mir = B.omics(); print('omics loaded', rna.shape, mir.shape, flush=True)
    if not B.reproduce(rna, mir): print('REPRODUCTION CHECK FAILED: stop'); sys.exit(1)
    if not same_as_stored(rna, mir, 'm_hnsc_ccnd1', B.meth_from_cache('hnsc')): print('REPRODUCTION CHECK (v214 set) FAILED: stop'); sys.exit(1)
    print('reproduction checks passed', flush=True)
    cancer_of, _ = C.have3(); cache = {}; cj = SETS / 'counts_mech_v219.json'; info = json.loads(cj.read_text()) if cj.exists() else {}
    for name, k in KEPT.items():
        if name in info and not info[name].get('skipped') and (SETS / f'{name}.npz').exists(): print('  already built', name, flush=True); continue
        s = pd.read_csv(k['labels']).set_index('patient').label.astype(str); s = s[~s.index.duplicated()]
        s = s[s.index.isin(set(cancer_of.index[cancer_of == k['cancer']]))]; lab0 = len(s)
        if k['study'] not in cache: cache[k['study']] = B.meth_from_cache(k['study'])
        M = cache[k['study']]; have = set(rna.index) & set(mir.index) & set(M.index); cov = sum(p in have for p in s.index) / max(lab0, 1)
        s = s[[p in have for p in s.index]]; vc = s.value_counts(); dropped = vc[vc < MINCLS].to_dict(); s = s[s.isin(vc[vc >= MINCLS].index)]; ids = sorted(s.index); kk = s.nunique()
        if cov < TIERMIN[k['tier']] or len(ids) < MINN or kk < 2:
            print(f'  SKIP {name}: coverage {cov:.3f} (tier {k["tier"]}), n {len(ids)}, k {kk}', flush=True); info[name] = {'skipped': True, 'coverage': cov, 'n': len(ids), 'k': kk}; continue
        b = B.blocks(ids, rna, mir, M); y = s.loc[ids].to_numpy().astype(str)
        np.savez_compressed(SETS / f'{name}.npz', ids=np.asarray(ids), y=y, **{f'{o}_X': v.to_numpy(np.float32) for o, v in b.items()}, **{f'{o}_cols': np.asarray(v.columns.astype(str)) for o, v in b.items()})
        BD.folds(name, y)
        info[name] = {'n': len(ids), 'k': int(kk), 'class': k['class'], 'tier': k['tier'], 'classes': s.loc[ids].value_counts().to_dict(), 'dropped_classes_lt25': dropped, 'coverage_all3': round(cov, 3), 'features': {o: int(v.shape[1]) for o, v in b.items()}}
        print(name, json.dumps(info[name], default=int), flush=True)
    cj.write_text(json.dumps(info, indent=2, default=int)); (DOC / 'counts_v219.json').write_text(json.dumps(info, indent=2, default=int))


if __name__ == '__main__':
    main()
