"""1단계 나머지 필터(회전가능결합/Brenk/원소 제한)를 step1_passed.csv 전체에 적용한다.

출력
  step1b_passed.csv : 모든 필터를 통과한 분자 (chembl_id, smiles, MW, logP, HBD, HBA, TPSA, RotB)
  step1b_stats.json : 필터별 탈락 수, 처리 속도
사용: python3 -I step1b_filter.py <입력csv> <출력디렉터리> [--workers N]
"""
import csv, json, os, sys, time
from multiprocessing import Pool

from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams

RDLogger.DisableLog('rdApp.*')

ALLOWED = {1, 6, 7, 8, 9, 15, 16, 17, 35}
MAX_ROTB = 10
CHUNK = 20000

_brenk = None


def _init():
    global _brenk
    p = FilterCatalogParams()
    p.AddCatalog(FilterCatalogParams.FilterCatalogs.BRENK)
    _brenk = FilterCatalog(p)


def _process(rows):
    """한 청크를 처리해 (통과 행 목록, 집계) 를 돌려준다."""
    kept, stats = [], dict(total=0, unparsed=0, rotb=0, brenk=0, element=0, passed=0)
    for row in rows:
        stats['total'] += 1
        m = Chem.MolFromSmiles(row[1])
        if m is None:
            stats['unparsed'] += 1
            continue
        rotb = Descriptors.NumRotatableBonds(m)
        fail = False
        if rotb > MAX_ROTB:
            stats['rotb'] += 1
            fail = True
        if any(a.GetAtomicNum() not in ALLOWED for a in m.GetAtoms()):
            stats['element'] += 1
            fail = True
        if _brenk.HasMatch(m):
            stats['brenk'] += 1
            fail = True
        if fail:
            continue
        stats['passed'] += 1
        kept.append(row + [rotb])
    return kept, stats


def _chunks(reader):
    buf = []
    for row in reader:
        buf.append(row)
        if len(buf) >= CHUNK:
            yield buf
            buf = []
    if buf:
        yield buf


def main():
    src = sys.argv[1]
    outdir = sys.argv[2]
    workers = 4
    if '--workers' in sys.argv:
        workers = int(sys.argv[sys.argv.index('--workers') + 1])
    os.makedirs(outdir, exist_ok=True)
    out_csv = os.path.join(outdir, 'step1b_passed.csv')
    assert not os.path.exists(out_csv), f'이미 있음, 덮어쓰지 않음: {out_csv}'

    total = dict(total=0, unparsed=0, rotb=0, brenk=0, element=0, passed=0)
    t0 = time.time()
    with open(src, newline='') as fin, open(out_csv, 'w', newline='') as fout:
        reader = csv.reader(fin)
        header = next(reader)
        writer = csv.writer(fout)
        writer.writerow(header[:7] + ['RotB'])
        with Pool(workers, initializer=_init) as pool:
            for kept, st in pool.imap(_process, _chunks(reader), chunksize=1):
                writer.writerows(r[:7] + [r[-1]] for r in kept)
                for k in total:
                    total[k] += st[k]
                if total['total'] % 200000 < CHUNK:
                    el = time.time() - t0
                    print(f"  {total['total']:,}개 처리, {total['passed']:,}개 통과, "
                          f"{total['total']/el:,.0f}분자/초", flush=True)

    elapsed = time.time() - t0
    total['elapsed_sec'] = round(elapsed, 1)
    total['molecules_per_sec'] = round(total['total'] / elapsed, 1)
    total['workers'] = workers
    total['pass_rate'] = round(100 * total['passed'] / total['total'], 2)
    with open(os.path.join(outdir, 'step1b_stats.json'), 'w') as f:
        json.dump(total, f, indent=2, ensure_ascii=False)
    print(json.dumps(total, indent=2, ensure_ascii=False))


if __name__ == '__main__':
    main()
