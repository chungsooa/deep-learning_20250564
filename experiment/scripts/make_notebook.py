"""4단계 도킹용 Colab 노트북을 생성한다 (Drive 없이도 동작하는 버전)."""
import json, sys

CENTER = (-9.294, 6.130, 26.348)
BOX = 24
cells = []


def splitlines_keepends(text):
    """ipynb의 source는 줄마다 끝에 개행이 있어야 한다. 없으면 Colab이 줄을 모두 이어붙여
    SyntaxError가 난다 (2026-12-15에 실제로 터졌음)."""
    lines = text.split('\n')
    return [l + '\n' for l in lines[:-1]] + [lines[-1]]


def md(t):
    cells.append({"cell_type": "markdown", "metadata": {}, "source": splitlines_keepends(t.strip())})


def code(t):
    cells.append({"cell_type": "code", "metadata": {}, "execution_count": None,
                  "outputs": [], "source": splitlines_keepends(t.strip('\n'))})


md("""
# PARP1 가상 스크리닝 — 4단계 도킹

설계 문서 `design/virtual_screening_pipeline.md`의 4단계를 실행한다.

## ✅ 재도킹 검증은 이미 통과했다 (2026-12-14)

| 항목 | 값 |
| --- | --- |
| 포켓 중심 | (−9.294, 6.130, 26.348), 박스 24 Å |
| 최상위 포즈 RMSD | **1.25 Å** (기준 < 2 Å) |
| 최상위 포즈 affinity | −13.48 kcal/mol |

**이 설정으로 나온 도킹 점수는 보고서에 써도 된다.** 2절은 다시 돌릴 필요 없고,
설정을 바꿨을 때만 재검증하면 된다.

## 이 노트북에서 할 일

| 절 | 하는 일 | GPU | 시간 |
| --- | --- | --- | --- |
| 1 | 도구 설치 | 불필요 | 5분 |
| 2 | 수용체 준비 (+ 재도킹 재검증, 선택) | 불필요 | 3분 |
| 3 | **4b 포즈 재채점** — 노트북에서 만든 포즈를 올려서 | 불필요 | 20분 |
| 4 | **4c GNINA CNN 정밀 재도킹** | **필요** | 50분 |

**4a 도킹(포즈 생성)은 Colab이 아니라 공주님 노트북에서 돌린다.**
775개 × 12초 = 약 2.6시간인데, 무료 Colab은 세션이 끊기고 Drive 마운트도 실패했기 때문이다.
윈도우에서 돌리는 방법은 `04_docking/run_docking_windows.py`에 있다.

## Drive 없이 쓰는 법

Drive 마운트가 "credential propagation was unsuccessful"로 실패하는 계정이 있다.
이 노트북은 **Drive를 쓰지 않는다.** 대신
- 입력은 왼쪽 파일 탭에 **끌어다 놓아** 올리고,
- 결과는 마지막 셀에서 **zip으로 묶어 내려받는다.**

세션이 끊기면 내려받은 zip을 다시 올리면 이어서 돌아간다.
""")

md("## 1. 도구 설치")

code("""
# Colab이 Python 3.13이라 `pip install vina`는 wheel 빌드에 실패한다.
# 그래서 AutoDock Vina와 GNINA는 정적 바이너리를 받아 명령줄로 쓴다.
import os
os.makedirs('/content/bin', exist_ok=True)

if not os.path.exists('/content/bin/vina'):
    !wget -q https://github.com/ccsb-scripps/AutoDock-Vina/releases/download/v1.2.5/vina_1.2.5_linux_x86_64 -O /content/bin/vina
    !chmod +x /content/bin/vina
if not os.path.exists('/content/bin/gnina'):
    !wget -q https://github.com/gnina/gnina/releases/download/v1.3/gnina -O /content/bin/gnina
    !chmod +x /content/bin/gnina

!apt-get -qq install -y openbabel > /dev/null 2>&1
!pip install -q rdkit 2>&1 | tail -1

!/content/bin/vina --version | head -2
!/content/bin/gnina --version | head -2
""")

code("""
# 작업 폴더 (Drive 아님 — 세션 안에서만 산다)
import os
BASE = '/content/parp1_screening'
for sub in ['receptor', 'ligands', 'poses', 'rescore', 'gnina', 'logs']:
    os.makedirs(f'{BASE}/{sub}', exist_ok=True)
CENTER = (-9.294, 6.130, 26.348)
BOX = 24
print('작업 폴더:', BASE)
""")

md("""
## 2. 수용체 준비

PDB 7KK4 (1.96 Å, 사람 PARP1 촉매 도메인, 올라파립 공결정).
비대칭 단위에 복합체가 둘이라 **체인 A만** 쓴다. 체인 B 중심은 (22.443, 6.144, 17.139)로 전혀 다르다.
""")

code("""
import urllib.request, numpy as np

pdb_path = f'{BASE}/receptor/7kk4.pdb'
if not os.path.exists(pdb_path):
    urllib.request.urlretrieve('https://files.rcsb.org/download/7KK4.pdb', pdb_path)

rec, lig = [], []
for line in open(pdb_path):
    t = line[:6].strip()
    if t == 'ATOM' and line[21] == 'A':
        rec.append(line)
    elif t == 'HETATM' and line[17:20].strip() == '09L' and line[21] == 'A':
        lig.append(line)
open(f'{BASE}/receptor/receptor_chainA.pdb', 'w').writelines(rec + ['END\\n'])
open(f'{BASE}/receptor/ligand_09L.pdb', 'w').writelines(lig + ['END\\n'])

xyz = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in lig])
print(f'수용체 {len(rec)}원자, 09L {len(lig)}원자')
print('계산된 중심:', tuple(round(float(v), 3) for v in xyz.mean(axis=0)), '| 설계값:', CENTER)
""")

code("""
# 수용체를 PDBQT로 (수소 첨가, pH 7.4)
!obabel {BASE}/receptor/receptor_chainA.pdb -O {BASE}/receptor/receptor.pdbqt -xr -p 7.4 --partialcharge gasteiger 2>&1 | tail -1
!head -2 {BASE}/receptor/receptor.pdbqt
""")

md("""
### (선택) 재도킹 재검증

이미 **RMSD 1.25 Å으로 통과**했으므로 다시 돌릴 필요는 없다.
포켓 중심이나 박스를 바꿨을 때만 돌린다.
""")

code("""
import numpy as np
!obabel {BASE}/receptor/ligand_09L.pdb -O /content/lig_ref.pdbqt -p 7.4 --partialcharge gasteiger 2>&1|tail -1
!obabel {BASE}/receptor/ligand_09L.pdb -O /content/lig_start.pdbqt -p 7.4 --gen3d 2>&1|tail -1
cx, cy, cz = CENTER
!/content/bin/vina --receptor {BASE}/receptor/receptor.pdbqt --ligand /content/lig_start.pdbqt \\
   --center_x {cx} --center_y {cy} --center_z {cz} --size_x {BOX} --size_y {BOX} --size_z {BOX} \\
   --exhaustiveness 16 --num_modes 10 --out /content/redock_poses.pdbqt

def heavy(block):
    out = []
    for l in block.splitlines():
        if l.startswith(('ATOM', 'HETATM')):
            el = (l[77:79].strip() or l[12:16].strip()[0]).upper()
            if el != 'H':
                out.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return np.array(out)

ref = heavy(open('/content/lig_ref.pdbqt').read())
rmsds = []
for b in open('/content/redock_poses.pdbqt').read().split('MODEL')[1:]:
    p = heavy(b)
    if p.shape == ref.shape:
        rmsds.append(float(np.sqrt(((p - ref) ** 2).sum(axis=1).mean())))
print('포즈별 RMSD:', [round(r, 2) for r in rmsds])
print(f'최상위 포즈 RMSD = {rmsds[0]:.2f} Å →', '통과' if rmsds[0] < 2 else '불통과')
""")

md("""
## 3. 4b 포즈 재채점 (GPU 불필요)

**먼저 `poses.zip`을 올린다.** 공주님 노트북에서 4a 도킹을 돌리면 `poses/` 폴더가 생기는데,
그 폴더를 통째로 zip으로 묶어 왼쪽 파일 탭에 끌어다 놓으면 된다.

재도킹 없이 **스코어링 함수만 바꿔** 점수를 다시 매긴다. 이번 설계의 핵심 절약이다.
Vina / Vinardo / GNINA CNN 세 계열의 **순위 합의**로 상위 120개를 고른다.
""")

code("""
# poses.zip 을 올린 뒤 실행
import zipfile, glob, os
if os.path.exists('/content/poses.zip'):
    with zipfile.ZipFile('/content/poses.zip') as z:
        z.extractall(f'{BASE}/poses_in')
pose_files = sorted(glob.glob(f'{BASE}/poses_in/**/*.pdbqt', recursive=True))
print(f'포즈 {len(pose_files)}개')
""")

code("""
import re, csv, time
rec = f'{BASE}/receptor/receptor.pdbqt'
out_csv = f'{BASE}/rescore/rescore.csv'

done = set()
if os.path.exists(out_csv):                      # 끊겼다 다시 돌려도 이어서 간다
    done = {r['chembl_id'] for r in csv.DictReader(open(out_csv))}
    print(f'이미 채점한 {len(done)}개는 건너뛴다')

write_header = not os.path.exists(out_csv)
t0 = time.time()
with open(out_csv, 'a', newline='') as f:
    w = csv.writer(f)
    if write_header:
        w.writerow(['chembl_id', 'vina_affinity', 'vinardo_affinity', 'cnn_score', 'cnn_affinity'])
    for i, pf in enumerate(pose_files):
        cid = os.path.basename(pf).replace('.pdbqt', '')
        if cid in done:
            continue
        g = !/content/bin/gnina --score_only -r {rec} -l {pf} --cnn_scoring rescore 2>/dev/null
        gt = '\\n'.join(g)
        v = !/content/bin/gnina --score_only -r {rec} -l {pf} --scoring vinardo --cnn_scoring none 2>/dev/null
        vt = '\\n'.join(v)
        def grab(txt, pat):
            m = re.search(pat + r'\\s+(-?[\\d.]+)', txt)
            return float(m.group(1)) if m else None
        w.writerow([cid, grab(gt, 'Affinity:'), grab(vt, 'Affinity:'),
                    grab(gt, 'CNNscore:'), grab(gt, 'CNNaffinity:')])
        f.flush()
        if (i + 1) % 50 == 0:
            print(f'  {i+1}/{len(pose_files)}  ({(time.time()-t0)/60:.1f}분)', flush=True)
print('저장:', out_csv)
""")

code("""
# 순위 합의 — 서로 다른 계열의 점수 3종이 같은 분자를 올리는지 본다
import pandas as pd
df = pd.read_csv(f'{BASE}/rescore/rescore.csv').dropna(subset=['vina_affinity', 'cnn_affinity'])
df['r_vina'] = df['vina_affinity'].rank()                      # 낮을수록 좋음
df['r_vinardo'] = df['vinardo_affinity'].rank()                # 낮을수록 좋음
df['r_cnn'] = df['cnn_affinity'].rank(ascending=False)         # 높을수록 좋음
df['consensus'] = df[['r_vina', 'r_vinardo', 'r_cnn']].mean(axis=1)
top = df.nsmallest(120, 'consensus')
top.to_csv(f'{BASE}/rescore/top120.csv', index=False)
print(top[['chembl_id', 'vina_affinity', 'vinardo_affinity', 'cnn_affinity', 'consensus']].head(12).to_string(index=False))
print(f'\\n상위 120개 → 4c로')
""")

md("""
## 4. 4c GNINA CNN 정밀 재도킹 (**GPU 필요**)

**런타임 > 런타임 유형 변경 > T4 GPU** 로 바꾸고 돌린다.
상위 120개만 다시 도킹한다. 리간드당 약 23초 → 약 46분으로 한 세션 안에 들어간다.
""")

code("""
import pandas as pd, time
top = pd.read_csv(f'{BASE}/rescore/top120.csv')
rec = f'{BASE}/receptor/receptor.pdbqt'
cx, cy, cz = CENTER
t0, done = time.time(), 0
for cid in top['chembl_id']:
    out = f'{BASE}/gnina/{cid}_cnn.sdf'
    if os.path.exists(out) and os.path.getsize(out) > 0:
        continue
    lig = f'{BASE}/poses_in/{cid}.pdbqt'
    if not os.path.exists(lig):
        continue
    !/content/bin/gnina -r {rec} -l {lig} -o {out} \\
        --center_x {cx} --center_y {cy} --center_z {cz} \\
        --size_x {BOX} --size_y {BOX} --size_z {BOX} \\
        --cnn_scoring rescore --num_modes 5 --seed 0 > /dev/null 2>&1
    done += 1
    if done % 10 == 0:
        print(f'  {done}개, {(time.time()-t0)/done:.0f}초/리간드, 경과 {(time.time()-t0)/60:.0f}분', flush=True)
print(f'완료 {done}개')
""")

md("""
## 5. 결과 내려받기 — **세션이 끊기기 전에 반드시 실행**

Drive를 안 쓰므로 결과는 세션과 함께 사라진다. 자주 내려받아 둔다.
다시 올리면 위 셀들이 이어서 돌아간다.
""")

code("""
from google.colab import files
!cd {BASE} && zip -qr /content/results.zip rescore gnina logs
print('크기:', round(os.path.getsize('/content/results.zip')/1e6, 1), 'MB')
files.download('/content/results.zip')
""")

md("""
## 다음 단계

- 4c 결과에서 CNNaffinity 상위 + CNNscore ≥ 0.7로 약 40개를 고른다
- 양성 대조군 검증: `validation_set.csv`(승인약물 4종 + 디코이 1,000개)를 같은 과정에 넣어
  4종이 상위 5% 안에 드는지 확인하고 EF1%를 보고한다
- 선택: PARP2 구조에 같은 과정을 돌려 선택성 지표를 만든다 (상위 40개만, 약 15분)
""")

nb = {"cells": cells,
      "metadata": {"colab": {"provenance": [], "gpuType": "T4"},
                   "kernelspec": {"display_name": "Python 3", "name": "python3"},
                   "language_info": {"name": "python"},
                   "accelerator": "GPU"},
      "nbformat": 4, "nbformat_minor": 0}
with open(sys.argv[1], 'w', encoding='utf-8') as f:
    json.dump(nb, f, ensure_ascii=False, indent=1)
print('생성:', sys.argv[1], f'({len(cells)} 셀)')
