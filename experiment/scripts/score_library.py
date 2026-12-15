"""2a단계: 학습한 모델 3종으로 전체 라이브러리에 활성 예측값을 매긴다.

설계 문서의 청크 구조를 그대로 따른다.
  - 5만 개 청크로 나눠 처리한다 (RAM 16GB 노트북 기준 청크당 약 100MB)
  - 청크마다 결과 파일을 따로 쓰고, 이미 있는 청크는 건너뛴다 → 중단돼도 이어서 돌릴 수 있다
  - 전체 지문 행렬은 절대 만들지 않는다

사용: python3 -I score_library.py <라이브러리csv> <models.pkl> <출력디렉터리> [--workers N]
"""
import csv, os, pickle, sys, time
from multiprocessing import Pool

import numpy as np
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Descriptors, rdFingerprintGenerator

RDLogger.DisableLog('rdApp.*')
CHUNK = 50000
MORGAN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
_S = {}


def _init(model_path):
    with open(model_path, 'rb') as f:
        d = pickle.load(f)
    _S['lgbm'] = d['lgbm_ecfp4']
    _S['rf'] = d['rf_desc']
    _S['train_fps'] = d['train_fps']
    _S['train_y'] = np.asarray(d['train_y'])


def _score_chunk(args):
    idx, rows, outdir = args
    out = os.path.join(outdir, f'shard_{idx:04d}.csv')
    if os.path.exists(out):
        return idx, 0, True

    ids, smis, fps_np, fps_rd, desc = [], [], [], [], []
    for cid, smi in rows:
        m = Chem.MolFromSmiles(smi)
        if m is None:
            continue
        fp = MORGAN.GetFingerprint(m)
        arr = np.zeros((2048,), dtype=np.uint8)
        DataStructs.ConvertToNumpyArray(fp, arr)
        d = []
        for _, fn in Descriptors.descList:
            try:
                v = fn(m)
            except Exception:
                v = 0.0
            d.append(0.0 if v is None or not np.isfinite(v) else float(v))
        ids.append(cid); smis.append(smi)
        fps_np.append(arr); fps_rd.append(fp); desc.append(d)

    if not ids:
        open(out, 'w').close()
        return idx, 0, False

    X_fp = np.array(fps_np)
    X_de = np.array(desc, dtype=np.float32)
    p_lgbm = _S['lgbm'].predict(X_fp)
    p_rf = _S['rf'].predict(X_de)

    tf, ty = _S['train_fps'], _S['train_y']
    p_knn = np.empty(len(fps_rd))
    max_sim = np.empty(len(fps_rd))
    for i, fp in enumerate(fps_rd):
        sims = np.array(DataStructs.BulkTanimotoSimilarity(fp, tf))
        top = np.argpartition(-sims, 5)[:5]
        w = sims[top]
        p_knn[i] = float(np.dot(w, ty[top]) / w.sum()) if w.sum() > 0 else float(ty.mean())
        max_sim[i] = float(sims.max())

    tmp = out + '.part'
    with open(tmp, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['chembl_id', 'lgbm_ecfp4', 'rf_desc', 'knn_tanimoto', 'max_train_sim'])
        for i, cid in enumerate(ids):
            w.writerow([cid, round(float(p_lgbm[i]), 4), round(float(p_rf[i]), 4),
                        round(float(p_knn[i]), 4), round(float(max_sim[i]), 4)])
    os.replace(tmp, out)
    return idx, len(ids), False


def _batches(path):
    with open(path, newline='') as f:
        r = csv.reader(f)
        next(r)
        buf, idx = [], 0
        for row in r:
            buf.append((row[0], row[1]))
            if len(buf) >= CHUNK:
                yield idx, buf, None
                idx += 1; buf = []
        if buf:
            yield idx, buf, None


def main():
    lib, model_path, outdir = sys.argv[1], sys.argv[2], sys.argv[3]
    workers = 4
    if '--workers' in sys.argv:
        workers = int(sys.argv[sys.argv.index('--workers') + 1])
    os.makedirs(outdir, exist_ok=True)

    tasks = ((i, rows, outdir) for i, rows, _ in _batches(lib))
    t0, done, skipped = time.time(), 0, 0
    with Pool(workers, initializer=_init, initargs=(model_path,)) as pool:
        for idx, n, was_skipped in pool.imap_unordered(_score_chunk, tasks, chunksize=1):
            if was_skipped:
                skipped += 1
                continue
            done += n
            el = time.time() - t0
            print(f'  청크 {idx:>3} 완료 — 누적 {done:,}개, {done/el:,.0f}분자/초, 경과 {el/60:.1f}분',
                  flush=True)
    print(f'완료: {done:,}개 신규 처리, 청크 {skipped}개 건너뜀, {(time.time()-t0)/60:.1f}분')


if __name__ == '__main__':
    main()
