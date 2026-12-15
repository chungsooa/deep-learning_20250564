"""2b단계 ChemBERTa-2 미세조정. 2a와 동일한 scaffold fold로 교차검증한다.

사전학습 트랜스포머 계열을 하나 넣는 것이 목적이다. CPU 학습이므로 에폭 수를 작게 잡는다.
"""
import csv, json, os, sys, time
from collections import defaultdict

import numpy as np
import torch
from rdkit import Chem, RDLogger
from rdkit.Chem.Scaffolds import MurckoScaffold
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score
from torch.utils.data import DataLoader, Dataset
from transformers import AutoModelForSequenceClassification, AutoTokenizer

RDLogger.DisableLog('rdApp.*')
MODEL = 'DeepChem/ChemBERTa-77M-MLM'
N_FOLDS, ACTIVE_CUTOFF = 5, 7.0
EPOCHS, BATCH, LR, MAXLEN = 8, 32, 3e-5, 128
torch.set_num_threads(4)


class DS(Dataset):
    def __init__(self, smiles, y, tok):
        self.e = tok(smiles, truncation=True, padding='max_length', max_length=MAXLEN,
                     return_tensors='pt')
        self.y = torch.tensor(y, dtype=torch.float32)

    def __len__(self):
        return len(self.y)

    def __getitem__(self, i):
        return {'input_ids': self.e['input_ids'][i], 'attention_mask': self.e['attention_mask'][i],
                'labels': self.y[i]}


def scaffold_folds(smiles, n=N_FOLDS):
    g = defaultdict(list)
    for i, smi in enumerate(smiles):
        m = Chem.MolFromSmiles(smi)
        g[MurckoScaffold.MurckoScaffoldSmiles(mol=m) if m else ''].append(i)
    folds = [[] for _ in range(n)]
    for _, idx in sorted(g.items(), key=lambda kv: -len(kv[1])):
        folds[min(range(n), key=lambda f: len(folds[f]))].extend(idx)
    return folds


def fit(tr_smiles, tr_y, tok, epochs=EPOCHS):
    model = AutoModelForSequenceClassification.from_pretrained(
        MODEL, num_labels=1, problem_type='regression')
    dl = DataLoader(DS(tr_smiles, tr_y, tok), batch_size=BATCH, shuffle=True)
    opt = torch.optim.AdamW(model.parameters(), lr=LR)
    model.train()
    for ep in range(epochs):
        tot = 0.0
        for b in dl:
            opt.zero_grad()
            out = model(input_ids=b['input_ids'], attention_mask=b['attention_mask'])
            loss = torch.nn.functional.mse_loss(out.logits.squeeze(-1), b['labels'])
            loss.backward(); opt.step()
            tot += loss.item()
        print(f'    epoch {ep+1}/{epochs} loss {tot/len(dl):.4f}', flush=True)
    return model


@torch.no_grad()
def predict(model, smiles, tok):
    model.eval()
    out = []
    for i in range(0, len(smiles), 128):
        e = tok(smiles[i:i+128], truncation=True, padding='max_length',
                max_length=MAXLEN, return_tensors='pt')
        out.append(model(**e).logits.squeeze(-1).numpy())
    return np.concatenate(out)


def main():
    train_csv, cand_csv, hold_csv, outdir = sys.argv[1:5]
    os.makedirs(outdir, exist_ok=True)
    tok = AutoTokenizer.from_pretrained(MODEL)

    rows = list(csv.DictReader(open(train_csv)))
    smiles = [r['smiles'] for r in rows]
    y = np.array([float(r['pchembl']) for r in rows])
    folds = scaffold_folds(smiles)

    preds = np.empty(len(y))
    t0 = time.time()
    for f in range(N_FOLDS):
        te = folds[f]
        tr = [i for g in range(N_FOLDS) if g != f for i in folds[g]]
        print(f'  fold {f} 학습 ({len(tr):,}개)', flush=True)
        m = fit([smiles[i] for i in tr], y[tr], tok)
        preds[np.array(te)] = predict(m, [smiles[i] for i in te], tok)
        print(f'  fold {f} 완료 — 누적 {(time.time()-t0)/60:.1f}분', flush=True)

    act = (y >= ACTIVE_CUTOFF).astype(int)
    res = {'rmse': float(np.sqrt(((y - preds) ** 2).mean())),
           'mae': float(np.abs(y - preds).mean()),
           'spearman': float(spearmanr(y, preds).statistic),
           'r2': float(1 - ((y - preds) ** 2).sum() / ((y - y.mean()) ** 2).sum()),
           'roc_auc': float(roc_auc_score(act, preds)),
           'minutes': round((time.time() - t0) / 60, 1)}
    print(json.dumps(res, indent=2), flush=True)

    print('최종 모델 학습...', flush=True)
    final = fit(smiles, y, tok)
    cand = list(csv.DictReader(open(cand_csv)))
    pc = predict(final, [r['smiles'] for r in cand], tok)
    with open(os.path.join(outdir, 'chemberta_candidate_preds.csv'), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['chembl_id', 'chemberta2'])
        for r, p in zip(cand, pc):
            w.writerow([r['chembl_id'], round(float(p), 4)])

    hold = list(csv.DictReader(open(hold_csv)))
    ph = predict(final, [r['smiles'] for r in hold], tok)
    res['holdout'] = [{'drug': h['holdout'], 'true_pchembl': float(h['pchembl']),
                       'chemberta2': round(float(p), 3)} for h, p in zip(hold, ph)]
    for h in res['holdout']:
        print(f"  {h['drug']:<6} 실제 {h['true_pchembl']} → ChemBERTa {h['chemberta2']}")
    json.dump(res, open(os.path.join(outdir, 'chemberta_cv.json'), 'w'), indent=2, ensure_ascii=False)
    np.savez_compressed(os.path.join(outdir, 'chemberta_cv_preds.npz'), y_true=y, pred=preds)


if __name__ == '__main__':
    main()
