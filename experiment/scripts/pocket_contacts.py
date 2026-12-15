"""최종 후보 8개와 승인 약물 4종의 도킹 포즈가 PARP1 니코틴아마이드 포켓의
핵심 잔기와 어떤 접촉을 만드는지 기하학적으로 집계한다.

수소는 수용체 구조에 없으므로, 수소결합은 **중원자 donor/acceptor 사이 거리 ≤ 3.5 Å**로
판정하는 통상적인 방식을 쓴다 (각도 조건 없음 → 상한 추정).
스태킹은 Tyr 곁사슬 고리 중심과 리간드 방향족 고리 중심 사이 거리 ≤ 5.5 Å로 본다.

사용: python3 -I pocket_contacts.py <receptor.pdb> <09L.pdb> <포즈디렉터리:라벨> ... <출력디렉터리>
"""
import csv, json, os, sys
from collections import defaultdict

import numpy as np

HB_CUT, HYDRO_CUT, STACK_CUT = 3.5, 4.0, 5.5
KEY = {863: 'Gly863', 904: 'Ser904', 907: 'Tyr907', 896: 'Tyr896',
       862: 'His862', 898: 'Ala898', 988: 'Glu988', 903: 'Lys903'}
TYR_RING = {'CG', 'CD1', 'CD2', 'CE1', 'CE2', 'CZ'}

recep_p, lig09l_p = sys.argv[1], sys.argv[2]
specs = sys.argv[3:-1]
outdir = sys.argv[-1]
os.makedirs(outdir, exist_ok=True)


def read_receptor(path):
    atoms = []
    for l in open(path):
        if not l.startswith('ATOM'):
            continue
        num = int(l[22:26])
        if num not in KEY:
            continue
        atoms.append(dict(res=num, name=l[12:16].strip(), el=(l[76:78].strip() or l[12:14].strip()[0]),
                          xyz=np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])))
    return atoms


def read_pose_pdbqt(path):
    """첫 MODEL(최고 점수 포즈)의 중원자만 읽는다."""
    out, started = [], False
    for l in open(path):
        if l.startswith('MODEL'):
            if started:
                break
            started = True
            continue
        if l.startswith('ENDMDL'):
            break
        if l.startswith(('ATOM', 'HETATM')):
            t = l[77:79].strip()
            if t in ('HD', 'H'):
                continue
            out.append(dict(ad=t, xyz=np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])]),
                            name=l[12:16].strip()))
    return out


def read_pdb_ligand(path):
    out = []
    for l in open(path):
        if l.startswith('HETATM'):
            el = l[76:78].strip()
            if el == 'H':
                continue
            out.append(dict(ad={'O': 'OA', 'N': 'NA'}.get(el, el), name=l[12:16].strip(),
                            xyz=np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])))
    return out


def analyse(lig, rec):
    """핵심 잔기별 최단 거리와 접촉 종류를 돌려준다."""
    L = np.array([a['xyz'] for a in lig])
    polar_l = np.array([i for i, a in enumerate(lig) if a['ad'] in ('OA', 'NA', 'N', 'O', 'SA')])
    res = {}
    for num, label in KEY.items():
        ra = [a for a in rec if a['res'] == num]
        if not ra:
            continue
        R = np.array([a['xyz'] for a in ra])
        d = np.linalg.norm(L[:, None, :] - R[None, :, :], axis=2)
        entry = dict(min_dist=round(float(d.min()), 2))
        # 수소결합: 리간드 극성 원자 ↔ 단백질 N/O
        pr = [i for i, a in enumerate(ra) if a['el'] in ('N', 'O')]
        if len(polar_l) and pr:
            sub = d[np.ix_(polar_l, pr)]
            entry['hbond'] = bool(sub.min() <= HB_CUT)
            entry['hbond_dist'] = round(float(sub.min()), 2)
            if entry['hbond']:
                i, j = np.unravel_index(sub.argmin(), sub.shape)
                entry['hbond_atom'] = ra[pr[j]]['name']
        else:
            entry['hbond'] = False
        entry['hydrophobic'] = bool(d.min() <= HYDRO_CUT)
        if label.startswith('Tyr'):
            ring = np.array([a['xyz'] for a in ra if a['name'] in TYR_RING])
            if len(ring) >= 6:
                c = ring.mean(axis=0)
                dl = np.linalg.norm(L - c, axis=1)
                # 리간드 쪽은 고리 판정 대신 중심에서 5.5 Å 안에 든 탄소 수로 본다
                entry['stack_center_dist'] = round(float(dl.min()), 2)
                entry['stacking'] = bool((dl <= STACK_CUT).sum() >= 5)
        res[label] = entry
    return res


rec = read_receptor(recep_p)
rows = []
ref = analyse(read_pdb_ligand(lig09l_p), rec)
rows.append(dict(label='올라파립 결정 구조 (09L)', group='결정 구조', ligand_id='09L', **{'_r': ref}))

for spec in specs:
    d, grp = spec.split(':', 1)
    ids_file = None
    if '=' in grp:
        grp, ids_file = grp.split('=', 1)
    ids = [r.split(',')[0] for r in open(ids_file).read().splitlines()[1:]] if ids_file else None
    for fn in sorted(os.listdir(d)):
        cid = fn.replace('.pdbqt', '')
        if ids is not None and cid not in ids:
            continue
        rows.append(dict(label=cid, group=grp, ligand_id=cid,
                         _r=analyse(read_pose_pdbqt(os.path.join(d, fn)), rec)))

flat = []
for r in rows:
    a = r['_r']
    flat.append(dict(
        ligand=r['label'], group=r['group'],
        Gly863_hbond=a.get('Gly863', {}).get('hbond'),
        Gly863_dist=a.get('Gly863', {}).get('hbond_dist'),
        Ser904_hbond=a.get('Ser904', {}).get('hbond'),
        Ser904_dist=a.get('Ser904', {}).get('hbond_dist'),
        Tyr907_stacking=a.get('Tyr907', {}).get('stacking'),
        Tyr907_dist=a.get('Tyr907', {}).get('stack_center_dist'),
        Tyr896_stacking=a.get('Tyr896', {}).get('stacking'),
        Tyr896_dist=a.get('Tyr896', {}).get('stack_center_dist'),
        His862_contact=a.get('His862', {}).get('hydrophobic'),
        Ala898_contact=a.get('Ala898', {}).get('hydrophobic'),
        Glu988_contact=a.get('Glu988', {}).get('hydrophobic'),
        Lys903_contact=a.get('Lys903', {}).get('hydrophobic'),
    ))
out_csv = os.path.join(outdir, 'pocket_contacts.csv')
assert not os.path.exists(out_csv), out_csv
with open(out_csv, 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(flat[0].keys())); w.writeheader(); w.writerows(flat)
print(json.dumps(flat, ensure_ascii=False, indent=1))
