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
    # 수치는 표 8에 전부 있으므로 범례에는 순번과 ID만 둔다.
    # 범례가 짧아야 축소 인쇄에서도 읽힌다.
    legends.append(f"{i}.  {r['chembl_id']}")

opts = Draw.rdMolDraw2D.MolDrawOptions()
opts.legendFontSize = 46
opts.legendFraction = 0.13
img = Draw.MolsToGridImage(mols, molsPerRow=2, subImgSize=(620, 420),
                           legends=legends, useSVG=False, drawOptions=opts)
img.save(sys.argv[2]) if hasattr(img, 'save') else open(sys.argv[2], 'wb').write(img.data)
print('saved', sys.argv[2], len(mols), '개')
