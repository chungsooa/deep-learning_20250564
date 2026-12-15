"""7단계: REINVENT 4 PubChem prior가 생성한 분자를 1~2단계 파이프라인에 재통과시킨다.

사용: python3 -I stage7_generated.py <sampled.csv> <trainset.csv> <library_scores.csv> <출력디렉터리>
"""
import csv, json, os, sys, time
from collections import defaultdict

import numpy as np
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Descriptors, QED, rdFingerprintGenerator
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
from sklearn.ensemble import RandomForestRegressor
import lightgbm as lgb

RDLogger.DisableLog('rdApp.*')
SEED = 0
MORGAN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
ALLOWED = {1, 6, 7, 8, 9, 15, 16, 17, 35}

sampled_p, train_p, lib_p, outdir = sys.argv[1:5]
os.makedirs(outdir, exist_ok=True)

def fp_np(m):
    a = np.zeros((2048,), dtype=np.uint8)
    DataStructs.ConvertToNumpyArray(MORGAN.GetFingerprint(m), a)
    return a

# ---------- 1) 생성 분자 읽기: 유효성 / 고유성 ----------
rows = list(csv.DictReader(open(sampled_p)))
n_raw = len(rows)
mols, canon = [], {}
for r in rows:
    m = Chem.MolFromSmiles(r['SMILES'])
    if m is None:
        continue
    c = Chem.MolToSmiles(m)
    if c in canon:
        continue
    canon[c] = float(r.get('NLL', 'nan') or 'nan')
    mols.append((c, m))
n_valid_unique = len(mols)

# ---------- 2) 1a + 1b 필터 ----------
p = FilterCatalogParams()
p.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
pains = FilterCatalog(p)
p2 = FilterCatalogParams()
p2.AddCatalog(FilterCatalogParams.FilterCatalogs.BRENK)
brenk = FilterCatalog(p2)

fail = defaultdict(int)
kept = []
for c, m in mols:
    mw, lp = Descriptors.MolWt(m), Descriptors.MolLogP(m)
    hd, ha = Descriptors.NumHDonors(m), Descriptors.NumHAcceptors(m)
    tpsa, rotb = Descriptors.TPSA(m), Descriptors.NumRotatableBonds(m)
    bad = False
    if mw > 500 or lp > 5 or hd > 5 or ha > 10:
        fail['lipinski'] += 1; bad = True
    if tpsa > 140 or rotb > 10:
        fail['veber'] += 1; bad = True
    if pains.HasMatch(m):
        fail['pains'] += 1; bad = True
    if brenk.HasMatch(m):
        fail['brenk'] += 1; bad = True
    if any(a.GetAtomicNum() not in ALLOWED for a in m.GetAtoms()):
        fail['element'] += 1; bad = True
    if bad:
        continue
    kept.append(dict(smiles=c, mol=m, MW=round(mw, 2), logP=round(lp, 3),
                     HBD=hd, HBA=ha, TPSA=round(tpsa, 2), RotB=rotb,
                     QED=round(QED.qed(m), 3), NLL=canon[c]))
print(f'원시 {n_raw} / 유효·고유 {n_valid_unique} / 1단계 통과 {len(kept)}', flush=True)

# ---------- 3) 2a 모델 학습 후 예측 ----------
tr = list(csv.DictReader(open(train_p)))
tr_mols = [Chem.MolFromSmiles(r['smiles']) for r in tr]
ok = [i for i, m in enumerate(tr_mols) if m is not None]
X = np.array([fp_np(tr_mols[i]) for i in ok], dtype=np.uint8)
y = np.array([float(tr[i]['pchembl']) for i in ok])
tr_fps = [MORGAN.GetFingerprint(tr_mols[i]) for i in ok]
tr_active_fps = [f for f, v in zip(tr_fps, y) if v >= 7.0]

t0 = time.time()
lgbm = lgb.LGBMRegressor(n_estimators=500, learning_rate=0.05, num_leaves=63,
                         random_state=SEED, n_jobs=4, verbose=-1).fit(X, y)
rf = RandomForestRegressor(n_estimators=300, random_state=SEED, n_jobs=4).fit(X, y)
print(f'학습 {time.time()-t0:.1f}초', flush=True)

if kept:
    Xg = np.array([fp_np(k['mol']) for k in kept], dtype=np.uint8)
    pl, pr = lgbm.predict(Xg), rf.predict(Xg)
    for k, a, b in zip(kept, pl, pr):
        k['pred_lgbm'] = round(float(a), 3)
        k['pred_rf'] = round(float(b), 3)
        f = MORGAN.GetFingerprint(k['mol'])
        k['max_sim_train'] = round(max(DataStructs.BulkTanimotoSimilarity(f, tr_fps)), 3)
        k['max_sim_active'] = round(max(DataStructs.BulkTanimotoSimilarity(f, tr_active_fps)), 3)

# ---------- 4) 라이브러리 기준선과 비교 ----------
lib = []
with open(lib_p) as fh:
    for r in csv.DictReader(fh):
        v = r.get('lgbm') or r.get('pred_lgbm') or r.get('lgbm_ecfp4')
        if v:
            lib.append(float(v))
lib = np.array(lib)
pcts = {}
if kept:
    srt = np.sort(lib)
    for k in kept:
        k['lib_percentile'] = round(100.0 * (1 - np.searchsorted(srt, k['pred_lgbm']) / len(srt)), 3)

# ---------- 5) 저장 ----------
cols = ['smiles', 'NLL', 'MW', 'logP', 'HBD', 'HBA', 'TPSA', 'RotB', 'QED',
        'pred_lgbm', 'pred_rf', 'max_sim_train', 'max_sim_active', 'lib_percentile']
out_csv = os.path.join(outdir, 'stage7_sampled_scored.csv')
assert not os.path.exists(out_csv), out_csv
with open(out_csv, 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=cols)
    w.writeheader()
    for k in sorted(kept, key=lambda d: -d['pred_lgbm']):
        w.writerow({c: k.get(c) for c in cols})

preds = np.array([k['pred_lgbm'] for k in kept]) if kept else np.array([])
stats = dict(
    source='REINVENT 4 PubChem prior (reinvent_pubchem.prior, md5 75052d5e93b2470e9c6684d369704f5f)',
    note='prior 기본 샘플링 결과 100개. PARP1 목적함수 강화학습은 미실행.',
    n_raw=n_raw, n_valid_unique=n_valid_unique,
    validity=round(n_valid_unique / n_raw, 4),
    n_stage1_passed=len(kept),
    stage1_pass_rate=round(len(kept) / n_valid_unique, 4) if n_valid_unique else None,
    stage1_library_pass_rate=0.4133,
    fail_counts=dict(fail),
    pred_lgbm=dict(mean=round(float(preds.mean()), 3), median=round(float(np.median(preds)), 3),
                   max=round(float(preds.max()), 3), min=round(float(preds.min()), 3)) if len(preds) else None,
    library_pred_lgbm=dict(mean=round(float(lib.mean()), 3), median=round(float(np.median(lib)), 3),
                           p99=round(float(np.percentile(lib, 99)), 3), n=len(lib)),
    n_above_lib_p99=int((preds >= np.percentile(lib, 99)).sum()) if len(preds) else 0,
    n_pred_ge_7=int((preds >= 7.0).sum()) if len(preds) else 0,
    max_sim_active_median=round(float(np.median([k['max_sim_active'] for k in kept])), 3) if kept else None,
)
with open(os.path.join(outdir, 'stage7_stats.json'), 'w') as fh:
    json.dump(stats, fh, ensure_ascii=False, indent=2)
print(json.dumps(stats, ensure_ascii=False, indent=2))
