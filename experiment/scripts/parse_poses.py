import os, sys, csv, json, statistics

posedir, outcsv, outjson = sys.argv[1], sys.argv[2], sys.argv[3]
assert not os.path.exists(outcsv), outcsv
rows = []
for fn in sorted(os.listdir(posedir)):
    if not fn.endswith('.pdbqt'): continue
    cid = fn[:-6]
    scores = []
    smiles = None
    with open(os.path.join(posedir, fn), errors='replace') as f:
        for line in f:
            if line.startswith('REMARK VINA RESULT:'):
                scores.append(float(line.split()[3]))
            elif smiles is None and line.startswith('REMARK SMILES ') and 'IDX' not in line:
                smiles = line.split(None, 2)[2].strip()
    if not scores:
        print('NO SCORE', fn); continue
    rows.append({'chembl_id': cid, 'vina_best': scores[0],
                 'vina_mean_top3': round(sum(scores[:3])/len(scores[:3]), 3),
                 'n_modes': len(scores),
                 'score_spread': round(scores[-1]-scores[0], 3),
                 'smiles': smiles or ''})

rows.sort(key=lambda r: r['vina_best'])
with open(outcsv, 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)

best = [r['vina_best'] for r in rows]
stats = {
    'n_ligands': len(rows),
    'vina_best_min': min(best), 'vina_best_max': max(best),
    'mean': round(statistics.mean(best), 3), 'median': round(statistics.median(best), 3),
    'sd': round(statistics.pstdev(best), 3),
    'percentiles': {p: round(statistics.quantiles(best, n=100)[p-1], 3) for p in (1, 5, 25, 50, 75, 95)},
    'olaparib_redock_reference': -13.48,
    'n_better_than_olaparib': sum(1 for s in best if s < -13.48),
    'n_le_minus12': sum(1 for s in best if s <= -12.0),
    'n_le_minus11': sum(1 for s in best if s <= -11.0),
    'n_le_minus10': sum(1 for s in best if s <= -10.0),
    'top20': [{'chembl_id': r['chembl_id'], 'vina_best': r['vina_best']} for r in rows[:20]],
}
json.dump(stats, open(outjson, 'w'), indent=1)
print(json.dumps(stats, indent=1)[:2000])
