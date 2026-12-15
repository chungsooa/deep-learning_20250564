"""2b 합의: 무거운 모델들의 예측을 모아 통과 집합을 확정한다."""
import csv, json, os, sys
import numpy as np

TOP_FRAC = 0.15   # 각 모델 상위 15%
MIN_AGREE = 2     # 2개 이상 모델에서 상위 15%


def load_map(path, key, val):
    out = {}
    for r in csv.DictReader(open(path)):
        out[r[key]] = float(r[val])
    return out


def main():
    base, outdir = sys.argv[1], sys.argv[2]
    cand = list(csv.DictReader(open(f'{base}/02_qsar/stage2a_passed.csv')))
    ids = [r['chembl_id'] for r in cand]

    models = {}
    # Chemprop: 예측 파일이 입력 순서와 같다 (smiles, pchembl)
    cp = f'{os.path.dirname(base)}/exp2b/chemprop_cand_preds.csv'
    if os.path.exists(cp):
        vals = [float(r['pchembl']) for r in csv.DictReader(open(cp))]
        if len(vals) == len(ids):
            models['chemprop'] = dict(zip(ids, vals))
    sv = f'{os.path.dirname(base)}/exp2b/svm/svm_candidate_preds.csv'
    if os.path.exists(sv):
        models['svm_rbf'] = load_map(sv, 'chembl_id', 'svm_rbf')
    cb = f'{os.path.dirname(base)}/exp2b/chemberta/chemberta_candidate_preds.csv'
    if os.path.exists(cb):
        models['chemberta2'] = load_map(cb, 'chembl_id', 'chemberta2')

    print('모인 모델:', list(models))
    arrays = {k: np.array([v.get(i, np.nan) for i in ids]) for k, v in models.items()}

    agree = np.zeros(len(ids), dtype=int)
    cuts = {}
    for k, a in arrays.items():
        valid = a[~np.isnan(a)]
        c = float(np.quantile(valid, 1 - TOP_FRAC))
        cuts[k] = c
        agree += (a >= c).astype(int)
        print(f'  {k}: 상위 {TOP_FRAC*100:.0f}% 기준 {c:.3f}')

    keep = agree >= MIN_AGREE
    print(f'\n2b 통과 ({MIN_AGREE}개 이상 합의): {keep.sum():,}개 / {len(ids):,}개')

    os.makedirs(outdir, exist_ok=True)
    fields = ['chembl_id', 'smiles', 'lgbm_ecfp4', 'rf_desc', 'knn_tanimoto'] + list(arrays) + ['n_agree']
    rows = []
    for j, r in enumerate(cand):
        if not keep[j]:
            continue
        o = {k: r[k] for k in ('chembl_id', 'smiles', 'lgbm_ecfp4', 'rf_desc', 'knn_tanimoto')}
        for k in arrays:
            o[k] = round(float(arrays[k][j]), 4)
        o['n_agree'] = int(agree[j])
        rows.append(o)
    rows.sort(key=lambda r: -np.mean([r[k] for k in arrays]))
    with open(os.path.join(outdir, 'stage2b_passed.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields); w.writeheader(); w.writerows(rows)

    json.dump({'models': list(models), 'top_frac': TOP_FRAC, 'min_agree': MIN_AGREE,
               'cutoffs': cuts, 'input': len(ids), 'passed': int(keep.sum())},
              open(os.path.join(outdir, 'stage2b_stats.json'), 'w'), indent=2, ensure_ascii=False)
    print('저장:', os.path.join(outdir, 'stage2b_passed.csv'))


if __name__ == '__main__':
    main()
