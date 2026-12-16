"""리간드 효율 정의 수정: 1.366×(−Vina)/HA  →  (−Vina)/HA.
Vina 점수는 이미 kcal/mol이라 1.366(RT·ln10) 환산이 필요 없다."""
import csv, json, os, sys
E = sys.argv[1]
ha = {}   # chembl_id -> heavy_atoms
def load(p):
    with open(p, newline='') as f: return list(csv.DictReader(f)), open(p).readline().rstrip('\n')
for p in ['04_docking/stage4a_results.csv', '04_docking/stage4b_results.csv']:
    rows, _ = load(os.path.join(E, p))
    for r in rows:
        if r.get('heavy_atoms'): ha[r['chembl_id']] = int(r['heavy_atoms'])
print('heavy_atoms 확보:', len(ha))

def newle(r):
    n = ha.get(r['chembl_id'])
    v = r.get('vina_best')
    if not n or not v: return None
    return round(-float(v) / n, 4)

for p in ['04_docking/stage4a_results.csv', '04_docking/stage4b_results.csv',
          '04_docking/stage4b_top120.csv', '06_final/stage6_scored120.csv',
          '06_final/final_candidates.csv']:
    path = os.path.join(E, p)
    with open(path, newline='') as f:
        rd = csv.DictReader(f); rows = list(rd); cols = rd.fieldnames
    n = 0
    for r in rows:
        le = newle(r)
        if le is not None and r.get('ligand_efficiency') not in (None, ''):
            r['ligand_efficiency'] = le; n += 1
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, cols); w.writeheader(); w.writerows(rows)
    print(f'{p}: {n}/{len(rows)}행 갱신')

for p in ['04_docking/stage4b_stats.json', '06_final/stage6_stats.json']:
    path = os.path.join(E, p)
    d = json.load(open(path))
    def walk(o):
        if isinstance(o, dict):
            if 'ligand_efficiency' in o and 'chembl_id' in o:
                n = ha.get(o['chembl_id']); v = o.get('vina_best')
                if n and v is not None:
                    o['ligand_efficiency'] = round(-float(v) / n, 4)
            for v in o.values(): walk(v)
        elif isinstance(o, list):
            for v in o: walk(v)
    walk(d)
    json.dump(d, open(path, 'w'), ensure_ascii=False, indent=1)
    print(p, '갱신')
