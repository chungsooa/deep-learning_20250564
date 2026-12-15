"""수업 실습의 용해도 모델 두 가지(RDKit 특성 MLP, Delaney 경험식)를 ESOL로 학습/평가하고
스크리닝 후보의 logS를 예측해 ADMET-AI 예측과 교차 확인한다."""
import csv, json, os, sys, time
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, Crippen
from sklearn.neural_network import MLPRegressor
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.model_selection import KFold
RDLogger.DisableLog('rdApp.*')

esol_csv, cand_csv, out_pred, out_json = sys.argv[1:5]

def feats(m):
    """Delaney 논문이 쓴 특성 계열: logP, 분자량, 회전결합수, 방향족 원자 비율 + TPSA, HBD."""
    heavy = m.GetNumHeavyAtoms()
    arom = sum(1 for a in m.GetAtoms() if a.GetIsAromatic())
    return [Crippen.MolLogP(m), Descriptors.MolWt(m),
            Descriptors.NumRotatableBonds(m), arom / heavy if heavy else 0.0,
            Descriptors.TPSA(m), Descriptors.NumHDonors(m)]

X, y = [], []
for r in csv.DictReader(open(esol_csv)):
    m = Chem.MolFromSmiles(r['smiles'])
    if m is None: continue
    X.append(feats(m)); y.append(float(r['measured log solubility in mols per litre']))
X, y = np.array(X), np.array(y)
print('ESOL 학습 분자', len(y))

def make_mlp():
    return make_pipeline(StandardScaler(),
                         MLPRegressor(hidden_layer_sizes=(128, 64), max_iter=2000,
                                      early_stopping=True, n_iter_no_change=30,
                                      random_state=0))

# Delaney 경험식 (1965 논문 계수) — 학습 없는 대조군
def delaney(f):
    logp, mw, rb, ap = f[0], f[1], f[2], f[3]
    return 0.16 - 0.63*logp - 0.0062*mw + 0.066*rb - 0.74*ap

t0 = time.time()
rmses, maes = [], []
for tr, te in KFold(5, shuffle=True, random_state=0).split(X):
    mdl = make_mlp().fit(X[tr], y[tr])
    p = mdl.predict(X[te])
    rmses.append(float(np.sqrt(((p - y[te])**2).mean())))
    maes.append(float(np.abs(p - y[te]).mean()))
cv_sec = time.time() - t0

dp = np.array([delaney(f) for f in X])
d_rmse = float(np.sqrt(((dp - y)**2).mean()))

t1 = time.time()
final = make_mlp().fit(X, y)
fit_sec = time.time() - t1

cands = list(csv.DictReader(open(cand_csv)))
cx, keep = [], []
for r in cands:
    m = Chem.MolFromSmiles(r['smiles'])
    if m is None: continue
    cx.append(feats(m)); keep.append(r)
cx = np.array(cx)
t2 = time.time()
mlp_pred = final.predict(cx)
pred_sec = time.time() - t2
del_pred = np.array([delaney(f) for f in cx])
admet = np.array([float(r['Solubility_AqSolDB']) for r in keep])

with open(out_pred, 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['chembl_id', 'logS_mlp_esol', 'logS_delaney', 'logS_admet_ai', 'smiles'])
    for r, a, b, c in zip(keep, mlp_pred, del_pred, admet):
        w.writerow([r['chembl_id'], round(float(a), 3), round(float(b), 3), round(float(c), 3), r['smiles']])

def corr(a, b):
    return float(np.corrcoef(a, b)[0, 1])

stats = {
    'esol_n': int(len(y)),
    'mlp': {'arch': '(128, 64) MLP, RDKit 특성 6개',
            'cv_rmse': round(float(np.mean(rmses)), 3), 'cv_rmse_sd': round(float(np.std(rmses)), 3),
            'cv_mae': round(float(np.mean(maes)), 3),
            'cv_seconds': round(cv_sec, 1), 'fit_seconds': round(fit_sec, 1)},
    'delaney_equation': {'rmse_on_esol': round(d_rmse, 3), 'note': '학습 없는 경험식 대조군'},
    'candidates_scored': len(keep),
    'predict_seconds': round(pred_sec, 2),
    'cross_check': {
        'pearson_mlp_vs_admetai': round(corr(mlp_pred, admet), 3),
        'pearson_delaney_vs_admetai': round(corr(del_pred, admet), 3),
        'pearson_mlp_vs_delaney': round(corr(mlp_pred, del_pred), 3),
        'mean_logS_mlp': round(float(mlp_pred.mean()), 3),
        'mean_logS_delaney': round(float(del_pred.mean()), 3),
        'mean_logS_admetai': round(float(admet.mean()), 3),
        'mlp_below_-5': int((mlp_pred < -5).sum()),
        'admetai_below_-5': int((admet < -5).sum()),
    },
}
json.dump(stats, open(out_json, 'w'), indent=1, ensure_ascii=False)
print(json.dumps(stats, indent=1, ensure_ascii=False))
