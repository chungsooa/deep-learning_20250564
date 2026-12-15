"""4a단계 도킹을 공주님 노트북(Windows)에서 돌린다.

무료 Colab은 세션이 끊기고 Drive 마운트도 실패하므로, 오래 걸리는 포즈 생성은
노트북에서 밤새 돌리는 쪽이 확실하다. WSL은 필요 없다 (Vina는 윈도우 바이너리가 있다).

준비물 (모두 같은 폴더에 둔다)
  vina.exe              https://github.com/ccsb-scripps/AutoDock-Vina/releases 에서 1.2.5 윈도우 버전
  receptor.pdbqt        Colab 2절에서 만든 파일 (또는 아래 --receptor-pdb 로 직접 변환)
  candidates.csv        experiment/04_docking/candidates.csv (chembl_id, smiles)

쓰는 법 (PowerShell 또는 cmd)
  pip install rdkit meeko gemmi
  python run_docking_windows.py --vina vina.exe --receptor receptor.pdbqt ^
         --ligands candidates.csv --out poses

특징
  - 리간드 하나당 결과 파일 하나. 이미 있으면 건너뛴다 → 껐다 켜도 이어서 돌아간다
  - --workers 로 병렬 수를 정한다 (기본 4; 8코어 저전력 CPU에서는 4~6이 적당)
  - 끝나면 poses 폴더를 zip으로 묶어 Colab 3절에 올린다
"""
import argparse, csv, os, shutil, subprocess, sys, tempfile, time
from concurrent.futures import ThreadPoolExecutor

CENTER = (-9.294, 6.130, 26.348)   # 7KK4 체인 A, 09L 중원자 중심 (재도킹 RMSD 1.25 Å로 검증됨)
BOX = 24


def prep_ligand(smiles, out_pdbqt):
    """SMILES → 3D 좌표 → PDBQT.

    Meeko를 쓰는 이유: 회전가능결합을 토션으로 제대로 잡아준다.
    직접 쓴 간이 PDBQT는 강체(TORSDOF 0)가 되어 도킹 품질이 크게 떨어진다.
    (예: 올라파립은 토션 4개가 잡혀야 맞다)
    """
    from meeko import MoleculePreparation, PDBQTWriterLegacy
    from rdkit import Chem
    from rdkit.Chem import AllChem
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return False
    m = Chem.AddHs(m)
    if AllChem.EmbedMolecule(m, randomSeed=0xC0FFEE) != 0:
        return False
    try:
        AllChem.MMFFOptimizeMolecule(m, maxIters=500)
    except Exception:
        pass
    try:
        setups = MoleculePreparation()(m)
        txt, ok, err = PDBQTWriterLegacy.write_string(setups[0])
    except Exception:
        return False
    if not ok:
        return False
    with open(out_pdbqt, 'w') as f:
        f.write(txt)
    return True


def dock_one(args):
    vina, receptor, cid, smiles, outdir, exhaustiveness = args
    out = os.path.join(outdir, f'{cid}.pdbqt')
    if os.path.exists(out) and os.path.getsize(out) > 0:
        return cid, 'skip'
    tmpdir = tempfile.mkdtemp()
    try:
        lig = os.path.join(tmpdir, 'lig.pdbqt')
        if not prep_ligand(smiles, lig):
            return cid, 'prep_fail'
        cmd = [vina, '--receptor', receptor, '--ligand', lig,
               '--center_x', str(CENTER[0]), '--center_y', str(CENTER[1]),
               '--center_z', str(CENTER[2]),
               '--size_x', str(BOX), '--size_y', str(BOX), '--size_z', str(BOX),
               '--exhaustiveness', str(exhaustiveness), '--num_modes', '5',
               '--cpu', '1', '--seed', '0',
               '--out', os.path.join(tmpdir, 'out.pdbqt')]
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=900)
        if r.returncode != 0 or not os.path.exists(os.path.join(tmpdir, 'out.pdbqt')):
            return cid, 'dock_fail'
        shutil.move(os.path.join(tmpdir, 'out.pdbqt'), out)
        return cid, 'ok'
    except subprocess.TimeoutExpired:
        return cid, 'timeout'
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--vina', required=True, help='vina.exe 경로')
    ap.add_argument('--receptor', required=True, help='receptor.pdbqt 경로')
    ap.add_argument('--ligands', required=True, help='candidates.csv (chembl_id, smiles)')
    ap.add_argument('--out', default='poses')
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--exhaustiveness', type=int, default=8)
    a = ap.parse_args()

    os.makedirs(a.out, exist_ok=True)
    rows = list(csv.DictReader(open(a.ligands, newline='')))
    todo = [(a.vina, a.receptor, r['chembl_id'], r['smiles'], a.out, a.exhaustiveness)
            for r in rows]
    print(f'리간드 {len(todo):,}개, 병렬 {a.workers}')

    t0 = time.time()
    counts = {'ok': 0, 'skip': 0, 'prep_fail': 0, 'dock_fail': 0, 'timeout': 0}
    with ThreadPoolExecutor(max_workers=a.workers) as ex:
        for i, (cid, st) in enumerate(ex.map(dock_one, todo), 1):
            counts[st] += 1
            if i % 25 == 0:
                el = time.time() - t0
                rate = el / max(1, counts['ok'])
                left = (len(todo) - i) * rate / 3600
                print(f'  {i}/{len(todo)}  성공 {counts["ok"]}  '
                      f'{rate:.1f}초/리간드  남은 시간 약 {left:.1f}시간', flush=True)
    print('\n결과:', counts)
    print(f'총 {(time.time()-t0)/60:.1f}분')
    print(f'\n다음: {a.out} 폴더를 zip으로 묶어 Colab 노트북 3절에 올린다')


if __name__ == '__main__':
    main()
