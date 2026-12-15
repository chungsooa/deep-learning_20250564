"""최종 후보 구조 그림. 범례는 한글 폰트 문제를 피해 영문·숫자만 쓴다."""
import csv, sys
from rdkit import Chem, RDLogger
from rdkit.Chem import Draw, AllChem
RDLogger.DisableLog('rdApp.*')

rows = list(csv.DictReader(open(sys.argv[1])))
mols, legends = [], []
for i, r in enumerate(rows, 1):
    m = Chem.MolFromSmiles(r['smiles'])
    AllChem.Compute2DCoords(m)
    mols.append(m)
    legends.append(
        f"{i}.  {r['chembl_id']}    Vina {float(r['vina_best']):.2f}   "
        f"LE {float(r['ligand_efficiency']):.2f}   pChEMBL {float(r['pred_pchembl_mean']):.2f}   "
        f"SA {r['sa_score']}   sim {r['max_sim_to_actives']}")

opts = Draw.rdMolDraw2D.MolDrawOptions()
opts.legendFontSize = 20
opts.legendFraction = 0.16
img = Draw.MolsToGridImage(mols, molsPerRow=2, subImgSize=(620, 420),
                           legends=legends, useSVG=False, drawOptions=opts)
img.save(sys.argv[2]) if hasattr(img, 'save') else open(sys.argv[2], 'wb').write(img.data)
print('saved', sys.argv[2], len(mols), '개')
