"""Chemprop D-MPNN을 2a와 동일한 scaffold fold로 5-fold 교차검증한다.

2a 모델과 같은 분할을 써야 성능 비교가 성립한다. chemprop 자체 분할 대신
우리가 만든 Murcko scaffold fold를 파일로 넘긴다.
"""
import csv, json, os, subprocess, sys, time
from collections import defaultdict

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem.Scaffolds import MurckoScaffold
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score

RDLogger.DisableLog('rdApp.*')
N_FOLDS = 5
ACTIVE_CUTOFF = 7.0
EPOCHS = 50


def scaffold_folds(smiles, n_folds=N_FOLDS):
    groups = defaultdict(list)
    for i, smi in enumerate(smiles):
        m = Chem.MolFromSmiles(smi)
        s = MurckoScaffold.MurckoScaffoldSmiles(mol=m) if m else ''
        groups[s].append(i)
    folds = [[] for _ in range(n_folds)]
    for _, idx in sorted(groups.items(), key=lambda kv: -len(kv[1])):
        folds[min(range(n_folds), key=lambda f: len(folds[f]))].extend(idx)
    return folds


def write(path, rows, header):
    with open(path, 'w', newline='') as f:
        w = csv.writer(f); w.writerow(header); w.writerows(rows)


def main():
    trainset, workdir = sys.argv[1], sys.argv[2]
    os.makedirs(workdir, exist_ok=True)
    rows = list(csv.DictReader(open(trainset)))
    smiles = [r['smiles'] for r in rows]
    y = np.array([float(r['pchembl']) for r in rows])
    folds = scaffold_folds(smiles)

    preds = np.full(len(y), np.nan)
    for f in range(N_FOLDS):
        fdir = os.path.join(workdir, f'fold{f}')
        pred_path = os.path.join(fdir, 'test_preds.csv')
        test_idx = folds[f]
        if os.path.exists(pred_path):          # 이미 한 fold는 건너뛴다
            print(f'fold {f}: 건너뜀 (결과 있음)', flush=True)
        else:
            os.makedirs(fdir, exist_ok=True)
            rest = [i for g in range(N_FOLDS) if g != f for i in folds[g]]
            n_val = max(1, len(rest) // 10)
            val_idx, tr_idx = rest[:n_val], rest[n_val:]
            # chemprop 2.x는 split 컬럼으로 분할을 받는다
            tagged = []
            tag = {}
            for i in tr_idx: tag[i] = 'train'
            for i in val_idx: tag[i] = 'val'
            for i in test_idx: tag[i] = 'test'
            for i in range(len(smiles)):
                tagged.append([smiles[i], y[i], tag[i]])
            write(f'{fdir}/data.csv', tagged, ['smiles', 'pchembl', 'split'])
            write(f'{fdir}/test.csv', [[smiles[i], y[i]] for i in test_idx], ['smiles', 'pchembl'])
            t0 = time.time()
            cmd = ['chemprop', 'train', '--data-path', f'{fdir}/data.csv',
                   '--splits-column', 'split',
                   '--task-type', 'regression', '--smiles-columns', 'smiles',
                   '--target-columns', 'pchembl', '--save-dir', fdir,
                   '--epochs', str(EPOCHS), '--warmup-epochs', '2',
                   '--num-replicates', '1', '--accelerator', 'cpu']
            r = subprocess.run(cmd, capture_output=True, text=True)
            if r.returncode != 0:
                print(r.stdout[-2000:]); print(r.stderr[-2000:]); raise SystemExit(f'fold {f} 실패')
            # 학습된 모델로 test 예측
            pr = subprocess.run(['chemprop', 'predict', '--test-path', f'{fdir}/test.csv',
                                 '--model-path', f'{fdir}/model_0/best.pt',
                                 '--preds-path', pred_path, '--accelerator', 'cpu'],
                                capture_output=True, text=True)
            if pr.returncode != 0:
                print(pr.stdout[-2000:]); print(pr.stderr[-2000:]); raise SystemExit(f'fold {f} 예측 실패')
            print(f'fold {f}: {time.time()-t0:.0f}초', flush=True)

        pf = list(csv.DictReader(open(pred_path)))
        col = [c for c in pf[0] if c != 'smiles'][0]
        for j, i in enumerate(test_idx):
            preds[i] = float(pf[j][col])

    act = (y >= ACTIVE_CUTOFF).astype(int)
    res = {'rmse': float(np.sqrt(((y - preds) ** 2).mean())),
           'mae': float(np.abs(y - preds).mean()),
           'spearman': float(spearmanr(y, preds).statistic),
           'r2': float(1 - ((y - preds) ** 2).sum() / ((y - y.mean()) ** 2).sum()),
           'roc_auc': float(roc_auc_score(act, preds))}
    print(json.dumps(res, indent=2))
    json.dump(res, open(os.path.join(workdir, 'chemprop_cv.json'), 'w'), indent=2)
    np.savez_compressed(os.path.join(workdir, 'chemprop_cv_preds.npz'), y_true=y, pred=preds)


if __name__ == '__main__':
    main()
