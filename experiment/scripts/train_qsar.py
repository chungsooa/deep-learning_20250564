"""2a단계 가벼운 QSAR 모델 3종을 학습하고 scaffold/random split으로 비교한다.

모델
  lgbm_ecfp4 : LightGBM + ECFP4(2048bit)        — 부스팅 트리 / 지문 표현
  rf_desc    : RandomForest + RDKit 기술자 200종 — 배깅 트리 / 물성 표현
  knn_tanimoto: Tanimoto k-NN (k=5)              — 학습 없는 사례 기반 대조군

사용: python3 -I train_qsar.py <trainset.csv> <holdout_drugs.csv> <출력디렉터리>
"""
import csv, json, os, pickle, sys, time
from collections import defaultdict

import numpy as np
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Descriptors, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from scipy.stats import spearmanr
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_absolute_error, mean_squared_error, roc_auc_score
import lightgbm as lgb

RDLogger.DisableLog('rdApp.*')
SEED = 0
N_FOLDS = 5
ACTIVE_CUTOFF = 7.0
MORGAN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
DESC_NAMES = [n for n, _ in Descriptors.descList]


def load(path):
    return list(csv.DictReader(open(path)))


def featurize(smiles_list):
    """ECFP4 비트벡터(numpy)와 RDKit 기술자 행렬을 함께 만든다."""
    fps_np, fps_rd, desc, ok = [], [], [], []
    for i, smi in enumerate(smiles_list):
        m = Chem.MolFromSmiles(smi)
        if m is None:
            continue
        fp = MORGAN.GetFingerprint(m)
        arr = np.zeros((2048,), dtype=np.uint8)
        DataStructs.ConvertToNumpyArray(fp, arr)
        fps_np.append(arr)
        fps_rd.append(fp)
        d = []
        for _, fn in Descriptors.descList:
            try:
                v = fn(m)
            except Exception:
                v = 0.0
            d.append(0.0 if v is None or np.isnan(v) or np.isinf(v) else float(v))
        desc.append(d)
        ok.append(i)
    return np.array(fps_np), fps_rd, np.array(desc, dtype=np.float32), ok


def scaffold_folds(smiles_list, n_folds=N_FOLDS):
    """Murcko scaffold 단위로 묶어 fold를 나눈다. 같은 골격이 학습/검증에 동시에 들어가지 않는다."""
    groups = defaultdict(list)
    for i, smi in enumerate(smiles_list):
        m = Chem.MolFromSmiles(smi)
        s = MurckoScaffold.MurckoScaffoldSmiles(mol=m) if m else ''
        groups[s].append(i)
    # 큰 골격 그룹부터 가장 작은 fold에 배정한다
    folds = [[] for _ in range(n_folds)]
    for _, idx in sorted(groups.items(), key=lambda kv: -len(kv[1])):
        folds[min(range(n_folds), key=lambda f: len(folds[f]))].extend(idx)
    return folds, len(groups)


def random_folds(n, n_folds=N_FOLDS):
    rng = np.random.default_rng(SEED)
    idx = rng.permutation(n)
    return [list(idx[i::n_folds]) for i in range(n_folds)]


def knn_predict(train_fps, train_y, test_fps, k=5):
    out = np.empty(len(test_fps))
    ty = np.asarray(train_y)
    for i, fp in enumerate(test_fps):
        sims = np.array(DataStructs.BulkTanimotoSimilarity(fp, train_fps))
        top = np.argpartition(-sims, k)[:k]
        w = sims[top]
        out[i] = float(np.dot(w, ty[top]) / w.sum()) if w.sum() > 0 else float(ty.mean())
    return out


def fit_predict(name, tr_idx, te_idx, X_fp, fps_rd, X_desc, y):
    if name == 'lgbm_ecfp4':
        m = lgb.LGBMRegressor(n_estimators=400, learning_rate=0.05, num_leaves=63,
                              min_child_samples=10, subsample=0.8, colsample_bytree=0.6,
                              random_state=SEED, verbose=-1, n_jobs=4)
        m.fit(X_fp[tr_idx], y[tr_idx])
        return m.predict(X_fp[te_idx]), m
    if name == 'rf_desc':
        m = RandomForestRegressor(n_estimators=300, min_samples_leaf=2, max_features='sqrt',
                                  random_state=SEED, n_jobs=4)
        m.fit(X_desc[tr_idx], y[tr_idx])
        return m.predict(X_desc[te_idx]), m
    if name == 'knn_tanimoto':
        tr_fps = [fps_rd[i] for i in tr_idx]
        te_fps = [fps_rd[i] for i in te_idx]
        return knn_predict(tr_fps, y[tr_idx], te_fps), None
    raise ValueError(name)


def metrics(y_true, y_pred):
    act = (y_true >= ACTIVE_CUTOFF).astype(int)
    out = {
        'rmse': float(np.sqrt(mean_squared_error(y_true, y_pred))),
        'mae': float(mean_absolute_error(y_true, y_pred)),
        'spearman': float(spearmanr(y_true, y_pred).statistic),
        'r2': float(1 - np.sum((y_true - y_pred) ** 2) / np.sum((y_true - y_true.mean()) ** 2)),
    }
    out['roc_auc'] = float(roc_auc_score(act, y_pred)) if 0 < act.sum() < len(act) else float('nan')
    return out


def main():
    train_csv, holdout_csv, outdir = sys.argv[1], sys.argv[2], sys.argv[3]
    os.makedirs(outdir, exist_ok=True)

    rows = load(train_csv)
    smiles = [r['smiles'] for r in rows]
    y_all = np.array([float(r['pchembl']) for r in rows])
    ids = [r['molecule_chembl_id'] for r in rows]

    print('특징 생성 중...', flush=True)
    t0 = time.time()
    X_fp, fps_rd, X_desc, ok = featurize(smiles)
    y = y_all[ok]
    ids = [ids[i] for i in ok]
    smiles = [smiles[i] for i in ok]
    print(f'  {len(ok):,}개 분자, ECFP4 {X_fp.shape}, 기술자 {X_desc.shape}, {time.time()-t0:.1f}초')

    sfolds, n_scaf = scaffold_folds(smiles)
    rfolds = random_folds(len(smiles))
    print(f'  Murcko 골격 {n_scaf:,}종')

    results, cv_preds = {}, {}
    for split_name, folds in (('scaffold', sfolds), ('random', rfolds)):
        for model in ('lgbm_ecfp4', 'rf_desc', 'knn_tanimoto'):
            preds = np.empty(len(y))
            t0 = time.time()
            for f in range(N_FOLDS):
                te = np.array(folds[f])
                tr = np.array([i for g in range(N_FOLDS) if g != f for i in folds[g]])
                p, _ = fit_predict(model, tr, te, X_fp, fps_rd, X_desc, y)
                preds[te] = p
            m = metrics(y, preds)
            m['seconds'] = round(time.time() - t0, 1)
            results[f'{split_name}/{model}'] = m
            cv_preds[f'{split_name}/{model}'] = preds
            print(f"  {split_name:<8} {model:<13} RMSE {m['rmse']:.3f}  Spearman {m['spearman']:.3f}  "
                  f"ROC-AUC {m['roc_auc']:.3f}  ({m['seconds']}초)", flush=True)

    # 전체 학습 데이터로 최종 모델을 다시 학습해 저장한다
    print('\n최종 모델 학습 중...', flush=True)
    final = {}
    all_idx = np.arange(len(y))
    for model in ('lgbm_ecfp4', 'rf_desc'):
        _, m = fit_predict(model, all_idx, all_idx[:1], X_fp, fps_rd, X_desc, y)
        final[model] = m
    with open(os.path.join(outdir, 'models.pkl'), 'wb') as f:
        pickle.dump({'lgbm_ecfp4': final['lgbm_ecfp4'], 'rf_desc': final['rf_desc'],
                     'train_fps': fps_rd, 'train_y': y, 'desc_names': DESC_NAMES}, f)

    # 홀드아웃 약물 예측
    hrows = load(holdout_csv)
    hX_fp, hfps, hX_desc, hok = featurize([r['smiles'] for r in hrows])
    holdout = []
    for j, i in enumerate(hok):
        r = hrows[i]
        p_lgbm = float(final['lgbm_ecfp4'].predict(hX_fp[j:j + 1])[0])
        p_rf = float(final['rf_desc'].predict(hX_desc[j:j + 1])[0])
        p_knn = float(knn_predict(fps_rd, y, [hfps[j]])[0])
        holdout.append({'drug': r['holdout'], 'molecule_chembl_id': r['molecule_chembl_id'],
                        'true_pchembl': float(r['pchembl']),
                        'lgbm_ecfp4': round(p_lgbm, 3), 'rf_desc': round(p_rf, 3),
                        'knn_tanimoto': round(p_knn, 3)})
        print(f"  {r['holdout']:<6} 실제 {r['pchembl']:<6} → LGBM {p_lgbm:.2f} / RF {p_rf:.2f} / kNN {p_knn:.2f}")

    with open(os.path.join(outdir, 'cv_results.json'), 'w') as f:
        json.dump({'results': results, 'n_molecules': len(y), 'n_scaffolds': n_scaf,
                   'holdout_predictions': holdout}, f, indent=2, ensure_ascii=False)
    np.savez_compressed(os.path.join(outdir, 'cv_predictions.npz'),
                        y_true=y, ids=np.array(ids), **{k.replace('/', '__'): v for k, v in cv_preds.items()})
    print('\n저장 완료:', outdir)


if __name__ == '__main__':
    main()
