"""4b 재채점 결과를 4a 표와 합치고 통계를 낸다."""
import csv, json, math, statistics, sys, os
import pathlib

# experiment 폴더 위치는 이 스크립트 기준으로 찾는다(환경에 무관하게 동작)
E = str(pathlib.Path(__file__).resolve().parent.parent)
res = {r['chembl_id']: r for r in csv.DictReader(open(sys.argv[1]))}
a4 = {r['chembl_id']: r for r in csv.DictReader(open(E + '/04_docking/stage4a_results.csv'))}

out = []
for cid, r in res.items():
    base = dict(a4.get(cid, {'chembl_id': cid}))
    base['vinardo_affinity'] = float(r['vinardo_affinity'])
    base['rank_vina'] = float(r['r_vina'])
    base['rank_vinardo'] = float(r['r_vinardo'])
    base['consensus_rank'] = float(r['consensus'])
    out.append(base)
out.sort(key=lambda d: d['consensus_rank'])
for i, d in enumerate(out, 1):
    d['stage4b_rank'] = i

cols = ['stage4b_rank','chembl_id','consensus_rank','vina_best','vinardo_affinity',
        'rank_vina','rank_vinardo','ligand_efficiency','heavy_atoms','mol_weight','qed',
        'pred_pchembl_mean','lgbm_ecfp4','chemprop','svm_rbf',
        'hERG','AMES','CYP3A4_Veith','CYP2D6_Veith','DILI',
        'Solubility_AqSolDB','Caco2_Wang','smiles']
path = sys.argv[2]
assert not os.path.exists(path), path
w = csv.DictWriter(open(path, 'w', newline=''), fieldnames=cols, extrasaction='ignore')
w.writeheader(); w.writerows(out)

top120 = out[:120]
with open(sys.argv[3], 'w', newline='') as f:
    w2 = csv.DictWriter(f, fieldnames=cols, extrasaction='ignore')
    w2.writeheader(); w2.writerows(top120)

vi = [float(d['vina_best']) for d in out]
vd = [d['vinardo_affinity'] for d in out]
mi, md = statistics.mean(vi), statistics.mean(vd)
num = sum((a-mi)*(b-md) for a, b in zip(vi, vd))
den = math.sqrt(sum((a-mi)**2 for a in vi) * sum((b-md)**2 for b in vd))
# 상위 120 겹침
t_vina = {d['chembl_id'] for d in sorted(out, key=lambda d: float(d['vina_best']))[:120]}
t_vdo = {d['chembl_id'] for d in sorted(out, key=lambda d: d['vinardo_affinity'])[:120]}

stats = {
    'n_rescored': len(out),
    'scoring_functions': ['AutoDock Vina', 'Vinardo'],
    'vinardo': {'min': round(min(vd),3), 'median': round(statistics.median(vd),3),
                'max': round(max(vd),3), 'mean': round(md,3)},
    'pearson_vina_vs_vinardo': round(num/den, 3),
    'top120_overlap': len(t_vina & t_vdo),
    'top120_overlap_pct': round(100*len(t_vina & t_vdo)/120, 1),
    'stage4b_passed': len(top120),
    'top10': [{'chembl_id': d['chembl_id'], 'vina': float(d['vina_best']),
               'vinardo': d['vinardo_affinity'],
               'ligand_efficiency': float(d['ligand_efficiency']) if d.get('ligand_efficiency') else None,
               'pred_pchembl': float(d['pred_pchembl_mean']) if d.get('pred_pchembl_mean') else None}
              for d in top120[:10]],
    'gnina_note': ('GNINA CNN은 무료 Colab에서 실행 불가. Colab이 CUDA 13으로 올라가며 '
                   'CUDA 12.9부터 삭제된 libnvToolsExt.so.1을 GNINA 1.3 바이너리가 요구함. '
                   '따라서 4b는 Vina/Vinardo 2종 합의로 수행했고 4c(GNINA 재도킹)는 미실행.'),
}
json.dump(stats, open(sys.argv[4], 'w'), indent=1, ensure_ascii=False)
print(json.dumps(stats, indent=1, ensure_ascii=False)[:1600])
