"""PARP2 활성 모델을 같은 방식으로 학습해 최종 후보 8개와 승인 약물 4종의 선택성을 본다.

선택성 지표 = 예측 pPARP1 − 예측 pPARP2. 양수면 PARP1 쪽으로 기운 것.
사용: python3 -I parp2_selectivity.py <parp2_clean.csv> <parp1_trainset.csv> <holdout_drugs.csv> <final.csv> <출력디렉터리>
"""
import csv, json, os, sys, time
from collections import defaultdict

import numpy as np
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.metrics import mean_squared_error, roc_auc_score
from scipy.stats import spearmanr
import lightgbm as lgb

RDLogger.DisableLog('rdApp.*')
SEED, NF = 0, 5
MORGAN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
p2_p, p1_p, drugs_p, final_p, outdir = sys.argv[1:6]
os.makedirs(outdir, exist_ok=True)
DRUGS = {'CHEMBL521686': '올라파립', 'CHEMBL1094636': '니라파립',
         'CHEMBL1173055': '루카파립', 'CHEMBL3137320': '탈라조파립'}


def fp(m):
    a = np.zeros((2048,), dtype=np.uint8)
    DataStructs.ConvertToNumpyArray(MORGAN.GetFingerprint(m), a)
    return a


def load(path, idc, smic, yc):
    out = []
    for r in csv.DictReader(open(path)):
        m = Chem.MolFromSmiles(r[smic])
        if m is None:
            continue
        out.append((r[idc], Chem.MolToSmiles(m), m, float(r[yc])))
    return out


def scaffold_folds(mols, n=NF):
    g = defaultdict(list)
    for i, m in enumerate(mols):
        g[MurckoScaffold.MurckoScaffoldSmiles(mol=m) or ''].append(i)
    folds = [[] for _ in range(n)]
    for _, idx in sorted(g.items(), key=lambda kv: -len(kv[1])):
        folds[min(range(n), key=lambda f: len(folds[f]))].extend(idx)
    return folds, len(g)


def fit(X, y):
    return lgb.LGBMRegressor(n_estimators=500, learning_rate=0.05, num_leaves=63,
                             random_state=SEED, n_jobs=4, verbose=-1).fit(X, y)


p2 = load(p2_p, 'molecule_chembl_id', 'smiles', 'pchembl')
p1 = load(p1_p, 'molecule_chembl_id', 'smiles', 'pchembl')
drug_ids = set(DRUGS)
p2 = [r for r in p2 if r[0] not in drug_ids]          # 승인 약물은 학습에서 제외
print(f'PARP2 학습 {len(p2)}개 / PARP1 학습 {len(p1)}개', flush=True)

p1_ids = {r[0] for r in p1}
overlap = sum(1 for r in p2 if r[0] in p1_ids)

# ---------- PARP2 모델 scaffold 5-fold 교차검증 ----------
X2 = np.array([fp(r[2]) for r in p2], dtype=np.uint8)
y2 = np.array([r[3] for r in p2])
folds, nscaf = scaffold_folds([r[2] for r in p2])
oof = np.zeros(len(p2))
t0 = time.time()
for f in folds:
    te = np.array(f)
    tr = np.array([i for i in range(len(p2)) if i not in set(f)])
    oof[te] = fit(X2[tr], y2[tr]).predict(X2[te])
cv = dict(rmse=round(float(np.sqrt(mean_squared_error(y2, oof))), 3),
          spearman=round(float(spearmanr(y2, oof).statistic), 3),
          auc=round(float(roc_auc_score((y2 >= 7).astype(int), oof)), 3)
          if 0 < (y2 >= 7).sum() < len(y2) else None,
          n=len(p2), n_scaffolds=nscaf, seconds=round(time.time() - t0, 1))
print('PARP2 scaffold CV', cv, flush=True)

# ---------- 전체 학습 후 예측 ----------
m2 = fit(X2, y2)
X1 = np.array([fp(r[2]) for r in p1], dtype=np.uint8)
m1 = fit(X1, np.array([r[3] for r in p1]))

targets = []
for cid, name in DRUGS.items():
    for r in csv.DictReader(open(drugs_p)):
        if r['molecule_chembl_id'] == cid:
            targets.append((name, '승인 약물', r['smiles']))
            break
for r in csv.DictReader(open(final_p)):
    targets.append((r['chembl_id'], '최종 후보', r['smiles']))

rows = []
p2_act_fps = [MORGAN.GetFingerprint(r[2]) for r in p2 if r[3] >= 7.0]
for name, grp, smi in targets:
    m = Chem.MolFromSmiles(smi)
    F = fp(m).reshape(1, -1)
    a, b = float(m1.predict(F)[0]), float(m2.predict(F)[0])
    rows.append(dict(ligand=name, group=grp, pred_parp1=round(a, 3), pred_parp2=round(b, 3),
                     selectivity=round(a - b, 3),
                     max_sim_parp2_actives=round(max(DataStructs.BulkTanimotoSimilarity(
                         MORGAN.GetFingerprint(m), p2_act_fps)), 3)))

out_csv = os.path.join(outdir, 'parp2_selectivity.csv')
assert not os.path.exists(out_csv), out_csv
with open(out_csv, 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)

d = [r for r in rows if r['group'] == '승인 약물']
c = [r for r in rows if r['group'] == '최종 후보']
stats = dict(
    parp2_target='CHEMBL5366 (UniProt Q9UGN5)',
    parp2_raw_rows=1083, parp2_unique=802, parp2_train_after_drug_holdout=len(p2),
    parp2_cv=cv,
    overlap_with_parp1_trainset=overlap,
    overlap_pct=round(overlap / len(p2) * 100, 1),
    drugs_selectivity=dict(median=round(float(np.median([r['selectivity'] for r in d])), 3),
                           values={r['ligand']: r['selectivity'] for r in d}),
    candidates_selectivity=dict(median=round(float(np.median([r['selectivity'] for r in c])), 3),
                                min=round(min(r['selectivity'] for r in c), 3),
                                max=round(max(r['selectivity'] for r in c), 3)),
    note='PARP1과 PARP2는 촉매 부위가 매우 비슷해 승인 약물도 선택성이 거의 없다. 선택성 0 부근이 정상이며, 큰 양수는 모델 차이일 가능성을 먼저 의심해야 한다.',
)
with open(os.path.join(outdir, 'parp2_stats.json'), 'w') as fh:
    json.dump(stats, fh, ensure_ascii=False, indent=2)
print(json.dumps(stats, ensure_ascii=False, indent=2))
for r in rows:
    print(f"  {r['ligand']:16s} {r['group']} P1 {r['pred_parp1']:.2f} / P2 {r['pred_parp2']:.2f} "
          f"→ 선택성 {r['selectivity']:+.2f} (P2 활성 유사도 {r['max_sim_parp2_actives']:.2f})")
