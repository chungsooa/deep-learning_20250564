import os, sys, csv, json, statistics
import pathlib
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, QED
RDLogger.DisableLog('rdApp.*')

# experiment 폴더 위치는 이 스크립트 기준으로 찾는다(환경에 무관하게 동작)
E = str(pathlib.Path(__file__).resolve().parent.parent)
scores = {r['chembl_id']: r for r in csv.DictReader(open(sys.argv[1]))}
preds  = {r['chembl_id']: r for r in csv.DictReader(open(E+'/02_qsar/stage2b_passed.csv'))}
admet  = {r['chembl_id']: r for r in csv.DictReader(open(E+'/03_admet/stage3_passed.csv'))}

ADM = ['hERG','AMES','CYP3A4_Veith','CYP2D6_Veith','DILI',
       'Solubility_AqSolDB','Caco2_Wang','Clearance_Hepatocyte_AZ','Half_Life_Obach']
out = []
for cid, s in scores.items():
    m = Chem.MolFromSmiles(s['smiles']) if s['smiles'] else None
    ha = m.GetNumHeavyAtoms() if m else 0
    vb = float(s['vina_best'])
    row = {'chembl_id': cid, 'smiles': s['smiles'],
           'vina_best': vb, 'vina_mean_top3': float(s['vina_mean_top3']),
           'heavy_atoms': ha,
           # LE = (−Vina 점수) ÷ 중원자 수. Vina 점수는 이미 kcal/mol이라 1.366(RT·ln10) 환산을 곱하지 않는다.
           'ligand_efficiency': round(-vb/ha, 4) if ha else '',
           'mol_weight': round(Descriptors.MolWt(m),1) if m else '',
           'qed': round(QED.qed(m),3) if m else ''}
    p = preds.get(cid, {})
    for k in ('lgbm_ecfp4','rf_desc','knn_tanimoto','chemprop','svm_rbf'):
        row[k] = p.get(k,'')
    vals = [float(p[k]) for k in ('lgbm_ecfp4','chemprop','svm_rbf') if p.get(k)]
    row['pred_pchembl_mean'] = round(statistics.mean(vals),3) if vals else ''
    a = admet.get(cid, {})
    for k in ADM:
        v = a.get(k,'')
        row[k] = round(float(v),4) if v else ''
    out.append(row)

out.sort(key=lambda r: r['vina_best'])
path = sys.argv[2]
assert not os.path.exists(path), path
w = csv.DictWriter(open(path,'w',newline=''), fieldnames=list(out[0].keys()))
w.writeheader(); w.writerows(out)

# size bias check
import math
xs = [r['heavy_atoms'] for r in out if r['heavy_atoms']]
ys = [r['vina_best'] for r in out if r['heavy_atoms']]
n = len(xs); mx, my = statistics.mean(xs), statistics.mean(ys)
num = sum((a-mx)*(b-my) for a,b in zip(xs,ys))
den = math.sqrt(sum((a-mx)**2 for a in xs)*sum((b-my)**2 for b in ys))
r_size = num/den
le = [r['ligand_efficiency'] for r in out if r['ligand_efficiency']]
pm = [float(r['pred_pchembl_mean']) for r in out if r['pred_pchembl_mean']!='']
vb = [r['vina_best'] for r in out if r['pred_pchembl_mean']!='']
mp, mv = statistics.mean(pm), statistics.mean(vb)
num2 = sum((a-mp)*(b-mv) for a,b in zip(pm,vb))
den2 = math.sqrt(sum((a-mp)**2 for a in pm)*sum((b-mv)**2 for b in vb))
print(json.dumps({
 'n': n,
 'heavy_atoms_mean': round(mx,1), 'heavy_atoms_range': [min(xs), max(xs)],
 'pearson_vina_vs_heavyatoms': round(r_size,3),
 'ligand_efficiency_mean': round(statistics.mean(le),3),
 'ligand_efficiency_max': max(le),
 'pearson_vina_vs_predicted_activity': round(num2/den2,3),
}, indent=1))
