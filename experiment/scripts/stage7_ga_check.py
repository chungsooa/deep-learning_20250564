"""GA 결과를 적합도로 쓰지 않은 모델 2종(RF+기술자, Tanimoto k-NN)으로 교차 검증한다."""
import csv, json, os, sys
import numpy as np
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Descriptors, rdFingerprintGenerator, RDConfig
from sklearn.ensemble import RandomForestRegressor
sys.path.append(os.path.join(RDConfig.RDContribDir, 'SA_Score'))
import sascorer  # noqa

RDLogger.DisableLog('rdApp.*')
MORGAN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
train_p, ga_p, final_p, outdir = sys.argv[1:5]

def desc(m):
    d = []
    for _, fn in Descriptors.descList:
        try:
            v = fn(m)
        except Exception:
            v = 0.0
        d.append(0.0 if v is None or np.isnan(v) or np.isinf(v) else float(v))
    return d

tr = list(csv.DictReader(open(train_p)))
tm = [Chem.MolFromSmiles(r['smiles']) for r in tr]
ok = [i for i, m in enumerate(tm) if m is not None]
Xd = np.array([desc(tm[i]) for i in ok], dtype=np.float32)
y = np.array([float(tr[i]['pchembl']) for i in ok])
tr_fps = [MORGAN.GetFingerprint(tm[i]) for i in ok]
rf = RandomForestRegressor(n_estimators=300, random_state=0, n_jobs=4).fit(Xd, y)

def knn(m, k=5):
    sims = np.array(DataStructs.BulkTanimotoSimilarity(MORGAN.GetFingerprint(m), tr_fps))
    idx = np.argsort(-sims)[:k]
    w = sims[idx]
    return float((w * y[idx]).sum() / w.sum()) if w.sum() > 0 else float(y.mean())

def evaluate(smis):
    mols = [Chem.MolFromSmiles(s) for s in smis]
    rfp = rf.predict(np.array([desc(m) for m in mols], dtype=np.float32))
    kp = np.array([knn(m) for m in mols])
    sa = np.array([sascorer.calculateScore(m) for m in mols])
    return rfp, kp, sa

ga = list(csv.DictReader(open(ga_p)))
ga_s = [r['smiles'] for r in ga]
ga_lgbm = np.array([float(r['pred_lgbm']) for r in ga])
ga_rf, ga_knn, ga_sa = evaluate(ga_s)

fin = list(csv.DictReader(open(final_p)))
fin_s = [r['smiles'] for r in fin]
fin_lgbm = np.array([float(r['pred_pchembl_mean']) for r in fin])
fin_rf, fin_knn, fin_sa = evaluate(fin_s)

for r, a, b, c in zip(ga, ga_rf, ga_knn, ga_sa):
    r['pred_rf'] = round(float(a), 3); r['pred_knn'] = round(float(b), 3); r['sa_score'] = round(float(c), 2)
with open(ga_p, 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(ga[0].keys())); w.writeheader(); w.writerows(ga)

out = dict(
    ga=dict(lgbm_median=round(float(np.median(ga_lgbm)), 3),
            rf_median=round(float(np.median(ga_rf)), 3),
            knn_median=round(float(np.median(ga_knn)), 3),
            sa_median=round(float(np.median(ga_sa)), 2),
            sa_over_45=int((ga_sa > 4.5).sum()), n=len(ga)),
    seeds=dict(lgbm_median=round(float(np.median(fin_lgbm)), 3),
               rf_median=round(float(np.median(fin_rf)), 3),
               knn_median=round(float(np.median(fin_knn)), 3),
               sa_median=round(float(np.median(fin_sa)), 2), n=len(fin)),
    gap_lgbm_minus_rf=round(float(np.median(ga_lgbm) - np.median(ga_rf)), 3),
    note='적합도로 쓴 LightGBM만 점수가 오르고 RF/k-NN은 따라오지 않으면 모델을 속인 것이다.',
)
with open(os.path.join(outdir, 'stage7_ga_crosscheck.json'), 'w') as fh:
    json.dump(out, fh, ensure_ascii=False, indent=2)
print(json.dumps(out, ensure_ascii=False, indent=2))
print('\n상위 5개 SMILES:')
for r in ga[:5]:
    print(' ', r['pred_lgbm'], r['smiles'])
