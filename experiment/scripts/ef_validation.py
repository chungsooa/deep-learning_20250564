"""검증셋 도킹 결과로 enrichment(EF)와 ROC-AUC를 계산한다."""
import os, sys, csv, json

posedir, setcsv, outcsv, outjson = sys.argv[1:5]
labels = {r['chembl_id']: r for r in csv.DictReader(open(setcsv))}

rows = []
for fn in sorted(os.listdir(posedir)):
    if not fn.endswith('.pdbqt'): continue
    cid = fn[:-6]
    best = None
    with open(os.path.join(posedir, fn), errors='replace') as f:
        for line in f:
            if line.startswith('REMARK VINA RESULT:'):
                best = float(line.split()[3]); break
    if best is None or cid not in labels: continue
    rows.append({'chembl_id': cid, 'vina_best': best,
                 'label': labels[cid]['label'], 'smiles': labels[cid]['smiles']})

rows.sort(key=lambda r: r['vina_best'])
N = len(rows)
n_act = sum(1 for r in rows if r['label'] == 'active')
for i, r in enumerate(rows, 1):
    r['rank'] = i
    r['percentile'] = round(100.0 * i / N, 3)

w = csv.DictWriter(open(outcsv, 'w', newline=''),
                   fieldnames=['rank','percentile','chembl_id','label','vina_best','smiles'])
w.writeheader()
for r in rows:
    w.writerow({k: r[k] for k in w.fieldnames})

def ef(frac):
    k = max(1, int(round(N * frac)))
    hits = sum(1 for r in rows[:k] if r['label'] == 'active')
    return {'top_n': k, 'hits': hits,
            'EF': round((hits / k) / (n_act / N), 2) if hits else 0.0}

# ROC-AUC (낮은 점수가 좋음 → 점수 오름차순이 곧 순위)
ranks = [i for i, r in enumerate(rows, 1) if r['label'] == 'active']
n_dec = N - n_act
auc = (sum(n_dec - (rk - j) for j, rk in enumerate(ranks, 1))) / (n_act * n_dec)

stats = {
    'n_total': N, 'n_actives': n_act, 'n_decoys': n_dec,
    'EF1pct': ef(0.01), 'EF5pct': ef(0.05), 'EF10pct': ef(0.10),
    'roc_auc': round(auc, 4),
    'actives': [{'chembl_id': r['chembl_id'], 'rank': r['rank'],
                 'percentile': r['percentile'], 'vina_best': r['vina_best']}
                for r in rows if r['label'] == 'active'],
    'decoy_score_median': sorted(r['vina_best'] for r in rows if r['label']=='decoy')[n_dec//2],
    'top10': [{'chembl_id': r['chembl_id'], 'label': r['label'], 'vina_best': r['vina_best']}
              for r in rows[:10]],
}
json.dump(stats, open(outjson, 'w'), indent=1)
print(json.dumps(stats, indent=1, ensure_ascii=False))
