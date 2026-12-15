"""PARP1 활성 원본에서 학습셋을 만든다.

중복 처리 방침 (보고서 근거로 남길 것)
  1) assay_type == 'B' (binding assay) 만 쓴다. 세포 기반(F)·ADMET(A) 측정은 타겟 결합과 다른 양을 재므로 뺀다.
  2) 사람(Homo sapiens) 타겟만 쓴다.
  3) 같은 분자에 측정이 여러 건이면 pChEMBL의 **중앙값**을 쓴다. 평균이 아니라 중앙값인 이유는
     실험실 간 이상치 하나가 값을 끌고 가지 않게 하기 위해서다.
  4) IC50/Ki/EC50/Kd를 한 축(pChEMBL)으로 묶는다. ChEMBL의 pchembl_value는 이미 -log10 변환값이라
     비교가 가능하지만, 측정 종류가 섞인 것은 근사이므로 분자별 편차(spread)를 함께 기록해 둔다.

사용: python3 -I build_trainset.py <활성csv> <출력디렉터리>
"""
import csv, json, os, sys
from collections import Counter
from statistics import median

from rdkit import Chem, RDLogger
RDLogger.DisableLog('rdApp.*')

# 양성 대조군: 학습에서 완전히 빼고 검증에만 쓴다
HOLDOUT = {
    'CHEMBL521686': '올라파립',
    'CHEMBL1094636': '니라파립',
    'CHEMBL1173055': '루카파립',
    'CHEMBL3137320': '탈라조파립',
}
ACTIVE_CUTOFF = 7.0   # pChEMBL >= 7 (약 100 nM) 을 활성으로 본다


def main():
    src, outdir = sys.argv[1], sys.argv[2]
    os.makedirs(outdir, exist_ok=True)

    per, skip = {}, Counter()
    for r in csv.DictReader(open(src)):
        if r.get('assay_type') != 'B':
            skip['not_binding'] += 1; continue
        smi, p = r.get('canonical_smiles'), r.get('pchembl_value')
        if not smi or not p:
            skip['missing'] += 1; continue
        e = per.setdefault(r['molecule_chembl_id'], {'smiles': smi, 'v': [], 't': set()})
        e['v'].append(float(p))
        e['t'].add(r.get('standard_type'))

    # SMILES 표준화 및 파싱 확인
    rows = []
    for mid, e in sorted(per.items()):
        m = Chem.MolFromSmiles(e['smiles'])
        if m is None:
            skip['unparsable'] += 1; continue
        rows.append({
            'molecule_chembl_id': mid,
            'smiles': Chem.MolToSmiles(m),
            'pchembl': round(median(e['v']), 3),
            'n_measurements': len(e['v']),
            'spread': round(max(e['v']) - min(e['v']), 3) if len(e['v']) > 1 else 0.0,
            'types': '|'.join(sorted(t for t in e['t'] if t)),
            'is_active': int(median(e['v']) >= ACTIVE_CUTOFF),
            'holdout': HOLDOUT.get(mid, ''),
        })

    train = [r for r in rows if not r['holdout']]
    held = [r for r in rows if r['holdout']]

    fields = list(rows[0].keys())
    for name, data in (('trainset.csv', train), ('holdout_drugs.csv', held), ('all_molecules.csv', rows)):
        with open(os.path.join(outdir, name), 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=fields); w.writeheader(); w.writerows(data)

    multi = [r for r in rows if r['n_measurements'] > 1]
    spreads = sorted(r['spread'] for r in multi)
    summary = {
        'source_rows_skipped': dict(skip),
        'unique_molecules': len(rows),
        'trainset': len(train),
        'holdout_drugs': len(held),
        'active_cutoff_pchembl': ACTIVE_CUTOFF,
        'n_active': sum(r['is_active'] for r in rows),
        'n_inactive': len(rows) - sum(r['is_active'] for r in rows),
        'molecules_with_repeat_measurements': len(multi),
        'spread_median': spreads[len(spreads) // 2] if spreads else None,
        'spread_p90': spreads[int(len(spreads) * 0.9)] if spreads else None,
        'spread_max': spreads[-1] if spreads else None,
        'standard_type_counts': dict(Counter(
            t for r in rows for t in r['types'].split('|') if t)),
    }
    with open(os.path.join(outdir, 'trainset_summary.json'), 'w') as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    print('\n홀드아웃 약물:')
    for r in held:
        print(f"  {r['holdout']:<6} pChEMBL {r['pchembl']}  (측정 {r['n_measurements']}회, 편차 {r['spread']})")


if __name__ == '__main__':
    main()
