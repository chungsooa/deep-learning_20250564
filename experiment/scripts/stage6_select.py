"""6단계 최종 후보 선정.
4b 통과 120개에 대해 (1) 합성 난이도 SA score, (2) 학습셋 대비 신규성,
(3) Butina 골격 군집화를 계산하고, 군집마다 하나씩 뽑아 최종 후보를 고른다."""
import csv, json, os, sys
import pathlib
from rdkit.Chem import RDConfig
sys.path.append(os.path.join(RDConfig.RDContribDir, 'SA_Score'))
import sascorer
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import AllChem, QED, Descriptors
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.ML.Cluster import Butina
RDLogger.DisableLog('rdApp.*')

# experiment 폴더 위치는 이 스크립트 기준으로 찾는다(환경에 무관하게 동작)
E = str(pathlib.Path(__file__).resolve().parent.parent)
top = list(csv.DictReader(open(sys.argv[1])))
train = list(csv.DictReader(open(E + '/02_qsar/trainset.csv')))
drugs = list(csv.DictReader(open(E + '/02_qsar/holdout_drugs.csv')))

gen = AllChem.GetMorganGenerator(radius=2, fpSize=2048)
def fp(smi):
    m = Chem.MolFromSmiles(smi)
    return (m, gen.GetFingerprint(m)) if m else (None, None)

# 학습셋 활성 분자(pChEMBL>=7)와 승인 약물에 대한 최대 유사도 = 신규성의 반대
act_fps = [fp(r['smiles'])[1] for r in train if float(r['pchembl']) >= 7]
act_fps = [f for f in act_fps if f is not None]
drug_fps = {}
for r in drugs:
    _, f = fp(r['smiles'])
    drug_fps[r.get('holdout') or r['molecule_chembl_id']] = f

rows, fps = [], []
for r in top:
    m, f = fp(r['smiles'])
    if m is None: continue
    sims = DataStructs.BulkTanimotoSimilarity(f, act_fps)
    dsims = {k: DataStructs.TanimotoSimilarity(f, v) for k, v in drug_fps.items() if v}
    best_drug = max(dsims, key=dsims.get)
    d = dict(r)
    d.update({
        'sa_score': round(sascorer.calculateScore(m), 2),
        'qed': round(QED.qed(m), 3),
        'mol_weight': round(Descriptors.MolWt(m), 1),
        'max_sim_to_actives': round(max(sims), 3),
        'nearest_drug': best_drug,
        'sim_to_nearest_drug': round(dsims[best_drug], 3),
        'scaffold': MurckoScaffold.MurckoScaffoldSmiles(mol=m) or '',
    })
    rows.append(d); fps.append(f)

# Butina 군집화 (Tanimoto 거리 0.35 = 유사도 0.65 이상이면 한 군집)
CUT = 0.35
n = len(fps)
dists = []
for i in range(1, n):
    sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps[:i])
    dists.extend(1 - s for s in sims)
clusters = Butina.ClusterData(dists, n, CUT, isDistData=True)
for ci, cl in enumerate(clusters, 1):
    for idx in cl:
        rows[idx]['cluster'] = ci
        rows[idx]['cluster_size'] = len(cl)

# 최종 점수: 도킹 합의 순위(낮을수록 좋음)와 예측 활성(높을수록 좋음)을 함께 본다
for d in rows:
    d['pred_pchembl_mean'] = float(d['pred_pchembl_mean']) if d.get('pred_pchembl_mean') else 0.0
    d['consensus_rank'] = float(d['consensus_rank'])
    d['ligand_efficiency'] = float(d['ligand_efficiency'])

rank_dock = {d['chembl_id']: i for i, d in
             enumerate(sorted(rows, key=lambda x: x['consensus_rank']), 1)}
rank_pred = {d['chembl_id']: i for i, d in
             enumerate(sorted(rows, key=lambda x: -x['pred_pchembl_mean']), 1)}
rank_le = {d['chembl_id']: i for i, d in
           enumerate(sorted(rows, key=lambda x: -x['ligand_efficiency']), 1)}
for d in rows:
    c = d['chembl_id']
    d['final_score'] = round((rank_dock[c] + rank_pred[c] + rank_le[c]) / 3, 2)

# 하드 기준: 합성 가능하고(SA<=4.5), 약물성 있고(QED>=0.4), 기존 활성의 복사본이 아닐 것
def eligible(d):
    return d['sa_score'] <= 4.5 and d['qed'] >= 0.40 and d['max_sim_to_actives'] < 0.85

rows.sort(key=lambda d: d['final_score'])
final, seen = [], set()
for d in rows:
    if not eligible(d) or d['cluster'] in seen: continue
    seen.add(d['cluster']); final.append(d)
    if len(final) == 8: break

cols = ['chembl_id','final_score','cluster','cluster_size','stage4b_rank','consensus_rank',
        'vina_best','vinardo_affinity','ligand_efficiency','pred_pchembl_mean',
        'sa_score','qed','mol_weight','max_sim_to_actives','nearest_drug','sim_to_nearest_drug',
        'hERG','AMES','CYP3A4_Veith','Solubility_AqSolDB','scaffold','smiles']
for path, data in ((sys.argv[2], rows), (sys.argv[3], final)):
    assert not os.path.exists(path), path
    w = csv.DictWriter(open(path, 'w', newline=''), fieldnames=cols, extrasaction='ignore')
    w.writeheader(); w.writerows(data)

stats = {
    'n_input': len(rows),
    'n_clusters': len(clusters),
    'butina_cutoff_tanimoto': 1 - CUT,
    'largest_cluster': max(len(c) for c in clusters),
    'singletons': sum(1 for c in clusters if len(c) == 1),
    'hard_filters': {'sa_score<=': 4.5, 'qed>=': 0.40, 'max_sim_to_actives<': 0.85},
    'n_eligible': sum(1 for d in rows if eligible(d)),
    'n_final': len(final),
    'sa_score': {'min': min(d['sa_score'] for d in rows),
                 'median': sorted(d['sa_score'] for d in rows)[len(rows)//2],
                 'max': max(d['sa_score'] for d in rows)},
    'novelty': {'min_sim': min(d['max_sim_to_actives'] for d in rows),
                'median_sim': sorted(d['max_sim_to_actives'] for d in rows)[len(rows)//2],
                'max_sim': max(d['max_sim_to_actives'] for d in rows)},
    'final': [{k: d[k] for k in ('chembl_id','cluster','final_score','vina_best',
                                 'vinardo_affinity','ligand_efficiency','pred_pchembl_mean',
                                 'sa_score','qed','max_sim_to_actives','nearest_drug',
                                 'sim_to_nearest_drug')} for d in final],
}
json.dump(stats, open(sys.argv[4], 'w'), indent=1, ensure_ascii=False)
print(json.dumps(stats, indent=1, ensure_ascii=False))
