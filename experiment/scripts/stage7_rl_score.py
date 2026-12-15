"""7단계 (3) REINVENT 강화학습 생성 분자를 1·2단계 파이프라인으로 채점한다.

보상에 활성이 들어가지 않았으므로, 활성 예측은 독립 지표다.
사용: python3 -I stage7_rl_score.py <analyzed.csv> <trainset.csv> <library_scores.csv> <final.csv> <출력디렉터리>
"""
import csv, json, os, sys, time

import numpy as np
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Descriptors, QED, rdFingerprintGenerator
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.ensemble import RandomForestRegressor
from sklearn.svm import SVR
import lightgbm as lgb

RDLogger.DisableLog('rdApp.*')
SEED = 0
MORGAN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
ALLOWED = {1, 6, 7, 8, 9, 15, 16, 17, 35}
gen_p, train_p, lib_p, final_p, outdir = sys.argv[1:6]
os.makedirs(outdir, exist_ok=True)

p = FilterCatalogParams(); p.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
pains = FilterCatalog(p)
p2 = FilterCatalogParams(); p2.AddCatalog(FilterCatalogParams.FilterCatalogs.BRENK)
brenk = FilterCatalog(p2)


def fp_np(m):
    a = np.zeros((2048,), dtype=np.uint8)
    DataStructs.ConvertToNumpyArray(MORGAN.GetFingerprint(m), a)
    return a


def desc(m):
    d = []
    for _, fn in Descriptors.descList:
        try:
            v = fn(m)
        except Exception:
            v = 0.0
        d.append(0.0 if v is None or np.isnan(v) or np.isinf(v) else float(v))
    return d


# ---------- 생성 분자 중복 제거 ----------
seen, mols = {}, []
for r in csv.DictReader(open(gen_p)):
    if r.get('rdkit_valid') != 'True':
        continue
    c = r.get('canonical_smiles') or ''
    if not c or c in seen:
        continue
    m = Chem.MolFromSmiles(c)
    if m is None:
        continue
    seen[c] = int(r['step'])
    mols.append((c, m, int(r['step'])))
print(f'고유 유효 분자 {len(mols)}개', flush=True)

# ---------- 1단계 필터 ----------
fail = dict(lipinski=0, veber=0, pains=0, brenk=0, element=0)
for c, m, st in mols:
    bad = False
    if Descriptors.MolWt(m) > 500 or Descriptors.MolLogP(m) > 5 or \
       Descriptors.NumHDonors(m) > 5 or Descriptors.NumHAcceptors(m) > 10:
        fail['lipinski'] += 1; bad = True
    if Descriptors.TPSA(m) > 140 or Descriptors.NumRotatableBonds(m) > 10:
        fail['veber'] += 1; bad = True
    if pains.HasMatch(m):
        fail['pains'] += 1; bad = True
    if brenk.HasMatch(m):
        fail['brenk'] += 1; bad = True
    if any(a.GetAtomicNum() not in ALLOWED for a in m.GetAtoms()):
        fail['element'] += 1; bad = True
    seen[c] = (st, not bad)
passed = [(c, m, seen[c][0]) for c, m, _ in mols if seen[c][1]]
print(f'1단계 통과 {len(passed)}개 ({len(passed)/len(mols)*100:.1f}%)', flush=True)

# ---------- 2a 모델 3종 학습 ----------
tr = list(csv.DictReader(open(train_p)))
tm = [Chem.MolFromSmiles(r['smiles']) for r in tr]
ok = [i for i, m in enumerate(tm) if m is not None]
Xf = np.array([fp_np(tm[i]) for i in ok], dtype=np.uint8)
Xd = np.array([desc(tm[i]) for i in ok], dtype=np.float32)
y = np.array([float(tr[i]['pchembl']) for i in ok])
act_fps = [MORGAN.GetFingerprint(tm[i]) for i, v in zip(ok, y) if v >= 7.0]
t0 = time.time()
lgbm = lgb.LGBMRegressor(n_estimators=500, learning_rate=0.05, num_leaves=63,
                         random_state=SEED, n_jobs=4, verbose=-1).fit(Xf, y)
rf = RandomForestRegressor(n_estimators=300, random_state=SEED, n_jobs=4).fit(Xd, y)
svm = SVR(C=10.0, gamma='scale').fit(Xf.astype(np.float32), y)
print(f'모델 3종 학습 {time.time()-t0:.0f}초', flush=True)

# ---------- 채점 ----------
t0 = time.time()
rows = []
CH = 2000
for i in range(0, len(passed), CH):
    blk = passed[i:i + CH]
    ms = [b[1] for b in blk]
    Fg = np.array([fp_np(m) for m in ms], dtype=np.uint8)
    Dg = np.array([desc(m) for m in ms], dtype=np.float32)
    pl, pr, ps = lgbm.predict(Fg), rf.predict(Dg), svm.predict(Fg.astype(np.float32))
    for (c, m, st), a, b, d in zip(blk, pl, pr, ps):
        f = MORGAN.GetFingerprint(m)
        rows.append(dict(smiles=c, step=st,
                         pred_lgbm=round(float(a), 3), pred_rf=round(float(b), 3),
                         pred_svm=round(float(d), 3),
                         QED=round(QED.qed(m), 3), MW=round(Descriptors.MolWt(m), 1),
                         logP=round(Descriptors.MolLogP(m), 2),
                         max_sim_active=round(max(DataStructs.BulkTanimotoSimilarity(f, act_fps)), 3),
                         murcko=MurckoScaffold.MurckoScaffoldSmiles(mol=m) or ''))
    print(f'  {i+len(blk)}/{len(passed)} ({time.time()-t0:.0f}초)', flush=True)

out_csv = os.path.join(outdir, 'stage7_rl_scored.csv')
assert not os.path.exists(out_csv), out_csv
with open(out_csv, 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader()
    w.writerows(sorted(rows, key=lambda r: -r['pred_lgbm']))

# ---------- 기준선 ----------
lib = np.array([float(r['lgbm_ecfp4']) for r in csv.DictReader(open(lib_p))])
p99 = float(np.percentile(lib, 99))
fin = list(csv.DictReader(open(final_p)))
pl = np.array([r['pred_lgbm'] for r in rows])
pr = np.array([r['pred_rf'] for r in rows])
ps = np.array([r['pred_svm'] for r in rows])
consensus = sum(1 for a, b, c in zip(pl, pr, ps) if (a >= 7) + (b >= 7) + (c >= 7) >= 2)

stats = dict(
    method='REINVENT 4 staged learning (DAP, sigma 128, 200 스텝 × 배치 128, CPU). 보상 = QED·SA·MW·logP 기하평균, IdenticalMurckoScaffold 다양성 필터',
    reward_has_activity=False,
    generated_total=25600, rdkit_valid_rate=0.9928,
    n_unique_valid=len(mols),
    n_stage1_passed=len(passed),
    stage1_pass_rate=round(len(passed) / len(mols), 4),
    stage1_library_pass_rate=0.4133,
    stage1_prior_pass_rate=0.4639,
    fail_counts=fail,
    pred_lgbm=dict(mean=round(float(pl.mean()), 3), median=round(float(np.median(pl)), 3),
                   p99=round(float(np.percentile(pl, 99)), 3), max=round(float(pl.max()), 3)),
    pred_rf_median=round(float(np.median(pr)), 3),
    pred_svm_median=round(float(np.median(ps)), 3),
    library_lgbm=dict(median=round(float(np.median(lib)), 3), p99=round(p99, 3), n=len(lib)),
    n_above_library_p99=int((pl >= p99).sum()),
    pct_above_library_p99=round(float((pl >= p99).mean()) * 100, 3),
    n_lgbm_ge_7=int((pl >= 7).sum()),
    pct_lgbm_ge_7=round(float((pl >= 7).mean()) * 100, 3),
    library_pct_lgbm_ge_7=7.224,
    n_consensus_2of3_ge_7=consensus,
    pct_consensus_2of3_ge_7=round(consensus / len(rows) * 100, 3),
    max_sim_active_median=round(float(np.median([r['max_sim_active'] for r in rows])), 3),
    n_unique_murcko_after_stage1=len({r['murcko'] for r in rows}),
    final8_lgbm_median=round(float(np.median([float(r['pred_pchembl_mean']) for r in fin])), 3),
)
with open(os.path.join(outdir, 'stage7_rl_stats.json'), 'w') as fh:
    json.dump(stats, fh, ensure_ascii=False, indent=2)
print(json.dumps(stats, ensure_ascii=False, indent=2))
