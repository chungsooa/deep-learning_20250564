"""2b단계 SVM(RBF) + ECFP4. 2a와 동일한 scaffold fold로 교차검증한다.

120만 개에는 쓸 수 없고 2a가 26,175개로 줄여준 뒤에야 쓸 수 있는 모델이다.
RBF 커널은 계산량이 표본 수의 제곱으로 늘기 때문이다. 이 점 자체가 자원 제약 대응 사례다.
"""
import csv, json, os, pickle, sys, time
from collections import defaultdict

import numpy as np
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score
from sklearn.svm import SVR

RDLogger.DisableLog('rdApp.*')
N_FOLDS, ACTIVE_CUTOFF = 5, 7.0
MORGAN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def fps(smiles):
    X, ok = [], []
    for i, smi in enumerate(smiles):
        m = Chem.MolFromSmiles(smi)
        if m is None:
            continue
        a = np.zeros((2048,), dtype=np.uint8)
        DataStructs.ConvertToNumpyArray(MORGAN.GetFingerprint(m), a)
        X.append(a); ok.append(i)
    return np.array(X, dtype=np.float32), ok


def scaffold_folds(smiles, n=N_FOLDS):
    g = defaultdict(list)
    for i, smi in enumerate(smiles):
        m = Chem.MolFromSmiles(smi)
        g[MurckoScaffold.MurckoScaffoldSmiles(mol=m) if m else ''].append(i)
    folds = [[] for _ in range(n)]
    for _, idx in sorted(g.items(), key=lambda kv: -len(kv[1])):
        folds[min(range(n), key=lambda f: len(folds[f]))].extend(idx)
    return folds


def main():
    train_csv, cand_csv, hold_csv, outdir = sys.argv[1:5]
    os.makedirs(outdir, exist_ok=True)

    rows = list(csv.DictReader(open(train_csv)))
    smiles = [r['smiles'] for r in rows]
    y_all = np.array([float(r['pchembl']) for r in rows])
    X, ok = fps(smiles)
    y = y_all[ok]
    smiles = [smiles[i] for i in ok]
    folds = scaffold_folds(smiles)
    print(f'학습 {len(y):,}개', flush=True)

    preds = np.empty(len(y))
    t0 = time.time()
    for f in range(N_FOLDS):
        te = np.array(folds[f])
        tr = np.array([i for g in range(N_FOLDS) if g != f for i in folds[g]])
        m = SVR(kernel='rbf', C=10.0, gamma='scale', epsilon=0.1, cache_size=500)
        m.fit(X[tr], y[tr])
        preds[te] = m.predict(X[te])
        print(f'  fold {f} 완료 ({time.time()-t0:.0f}초)', flush=True)

    act = (y >= ACTIVE_CUTOFF).astype(int)
    res = {'rmse': float(np.sqrt(((y - preds) ** 2).mean())),
           'mae': float(np.abs(y - preds).mean()),
           'spearman': float(spearmanr(y, preds).statistic),
           'r2': float(1 - ((y - preds) ** 2).sum() / ((y - y.mean()) ** 2).sum()),
           'roc_auc': float(roc_auc_score(act, preds)),
           'seconds': round(time.time() - t0, 1)}
    print(json.dumps(res, indent=2))

    print('최종 모델 학습...', flush=True)
    final = SVR(kernel='rbf', C=10.0, gamma='scale', epsilon=0.1, cache_size=500).fit(X, y)

    cand = list(csv.DictReader(open(cand_csv)))
    Xc, okc = fps([r['smiles'] for r in cand])
    t1 = time.time()
    pc = final.predict(Xc)
    print(f'후보 {len(okc):,}개 추론 {time.time()-t1:.0f}초', flush=True)
    with open(os.path.join(outdir, 'svm_candidate_preds.csv'), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['chembl_id', 'svm_rbf'])
        for j, i in enumerate(okc):
            w.writerow([cand[i]['chembl_id'], round(float(pc[j]), 4)])

    hold = list(csv.DictReader(open(hold_csv)))
    Xh, okh = fps([r['smiles'] for r in hold])
    ph = final.predict(Xh)
    hold_out = [{'drug': hold[i]['holdout'], 'true_pchembl': float(hold[i]['pchembl']),
                 'svm_rbf': round(float(ph[j]), 3)} for j, i in enumerate(okh)]
    for h in hold_out:
        print(f"  {h['drug']:<6} 실제 {h['true_pchembl']} → SVM {h['svm_rbf']}")

    res['holdout'] = hold_out
    json.dump(res, open(os.path.join(outdir, 'svm_cv.json'), 'w'), indent=2, ensure_ascii=False)
    np.savez_compressed(os.path.join(outdir, 'svm_cv_preds.npz'), y_true=y, pred=preds)
    with open(os.path.join(outdir, 'svm_model.pkl'), 'wb') as f:
        pickle.dump(final, f)


if __name__ == '__main__':
    main()
