"""3단계: ADMET-AI(41개 엔드포인트) + ESOL 경험식으로 독성·흡수 필터를 적용한다."""
import csv, json, math, os, sys
import numpy as np
from rdkit import Chem, RDLogger, Descriptors

RDLogger.DisableLog('rdApp.*')
CHUNK = 2000


def esol(m):
    """Delaney ESOL 경험식 — 학습 모델과 교차 확인할 용도의 독립적인 추정치."""
    logp = Descriptors.MolLogP(m)
    mw = Descriptors.MolWt(m)
    rb = Descriptors.NumRotatableBonds(m)
    aromatic = sum(1 for a in m.GetAtoms() if a.GetIsAromatic())
    heavy = m.GetNumHeavyAtoms()
    ap = aromatic / heavy if heavy else 0.0
    return 0.16 - 0.63 * logp - 0.0062 * mw + 0.066 * rb - 0.74 * ap


def main():
    src, outdir = sys.argv[1], sys.argv[2]
    os.makedirs(outdir, exist_ok=True)
    from admet_ai import ADMETModel
    model = ADMETModel()

    rows = list(csv.DictReader(open(src)))
    smiles = [r['smiles'] for r in rows]
    print(f'입력 {len(rows):,}개', flush=True)

    preds = []
    for i in range(0, len(smiles), CHUNK):
        part = model.predict(smiles=smiles[i:i + CHUNK])
        preds.append(part)
        print(f'  {min(i+CHUNK, len(smiles)):,}/{len(smiles):,}', flush=True)
    import pandas as pd
    df = pd.concat(preds)
    df.insert(0, 'chembl_id', [r['chembl_id'] for r in rows])
    df['esol_logS'] = [esol(Chem.MolFromSmiles(s)) for s in smiles]
    df.to_csv(os.path.join(outdir, 'admet_predictions.csv'), index=False)
    print('열 수:', len(df.columns))

    def col(*names):
        for n in names:
            if n in df.columns:
                return df[n]
        return None

    checks, reasons = {}, {}
    spec = [
        ('hERG', ['hERG'], lambda v: v < 0.5),
        ('AMES', ['AMES'], lambda v: v < 0.5),
        ('DILI', ['DILI'], lambda v: v < 0.5),
        ('CYP3A4', ['CYP3A4_Veith'], lambda v: v < 0.7),
        ('CYP2D6', ['CYP2D6_Veith'], lambda v: v < 0.7),
        ('logS', ['Solubility_AqSolDB'], lambda v: v >= -5.0),
        ('logP', ['Lipophilicity_AstraZeneca'], lambda v: (v >= 1.0) & (v <= 4.0)),
    ]
    keep = np.ones(len(df), dtype=bool)
    for name, cands, test in spec:
        c = col(*cands)
        if c is None:
            print(f'  [건너뜀] 열 없음: {name}')
            continue
        ok = test(c.values)
        reasons[name] = int((~ok).sum())
        keep &= ok
        checks[name] = {'column': [x for x in cands if x in df.columns][0],
                        'failed': int((~ok).sum())}

    # Caco-2 상위 50%
    c = col('Caco2_Wang')
    if c is not None:
        med = float(np.nanmedian(c.values))
        ok = c.values >= med
        reasons['Caco2_상위50%'] = int((~ok).sum())
        checks['Caco2'] = {'column': 'Caco2_Wang', 'median': med, 'failed': int((~ok).sum())}
        keep &= ok

    print(f'\n3단계 통과: {keep.sum():,} / {len(df):,}  ({100*keep.sum()/len(df):.1f}%)')
    print('탈락 사유별 (중복 포함):')
    for k, v in sorted(reasons.items(), key=lambda kv: -kv[1]):
        print(f'  {k:<16} {v:,}')

    out = df[keep].copy()
    smap = {r['chembl_id']: r['smiles'] for r in rows}
    out.insert(1, 'smiles', [smap[c] for c in out['chembl_id']])
    out.to_csv(os.path.join(outdir, 'stage3_passed.csv'), index=False)

    json.dump({'input': len(df), 'passed': int(keep.sum()),
               'pass_rate_pct': round(100 * keep.sum() / len(df), 2),
               'checks': checks, 'fail_counts': reasons},
              open(os.path.join(outdir, 'stage3_stats.json'), 'w'), indent=2, ensure_ascii=False)
    print('저장:', os.path.join(outdir, 'stage3_passed.csv'))


if __name__ == '__main__':
    main()
