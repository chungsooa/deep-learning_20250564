"""7단계 (2) STONED-SELFIES 유전 알고리즘으로 PARP1 활성을 직접 최적화한다.

최종 후보 8개를 씨앗으로 SELFIES 문자열을 변이시키고, 2a LightGBM 예측 활성을 적합도로 쓴다.
1단계 필터(Lipinski/Veber/PAINS/Brenk/원소)를 통과하지 못한 자식은 버린다.

사용: python3 -I stage7_ga.py <trainset.csv> <final_candidates.csv> <출력디렉터리>
"""
import csv, json, os, random, sys, time

import numpy as np
import selfies as sf
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Descriptors, QED, rdFingerprintGenerator
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
import lightgbm as lgb

RDLogger.DisableLog('rdApp.*')
SEED = 0
random.seed(SEED); np.random.seed(SEED)
MORGAN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
ALLOWED = {1, 6, 7, 8, 9, 15, 16, 17, 35}
POP, GENS, CHILDREN = 100, 40, 8

train_p, final_p, outdir = sys.argv[1:4]
os.makedirs(outdir, exist_ok=True)

p = FilterCatalogParams(); p.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
pains = FilterCatalog(p)
p2 = FilterCatalogParams(); p2.AddCatalog(FilterCatalogParams.FilterCatalogs.BRENK)
brenk = FilterCatalog(p2)


def fp_np(m):
    a = np.zeros((2048,), dtype=np.uint8)
    DataStructs.ConvertToNumpyArray(MORGAN.GetFingerprint(m), a)
    return a


def stage1_ok(m):
    if Descriptors.MolWt(m) > 500 or Descriptors.MolLogP(m) > 5:
        return False
    if Descriptors.NumHDonors(m) > 5 or Descriptors.NumHAcceptors(m) > 10:
        return False
    if Descriptors.TPSA(m) > 140 or Descriptors.NumRotatableBonds(m) > 10:
        return False
    if any(a.GetAtomicNum() not in ALLOWED for a in m.GetAtoms()):
        return False
    return not (pains.HasMatch(m) or brenk.HasMatch(m))


# ---------- 모델 학습 ----------
tr = list(csv.DictReader(open(train_p)))
tm = [Chem.MolFromSmiles(r['smiles']) for r in tr]
ok = [i for i, m in enumerate(tm) if m is not None]
X = np.array([fp_np(tm[i]) for i in ok], dtype=np.uint8)
y = np.array([float(tr[i]['pchembl']) for i in ok])
tr_fps = [MORGAN.GetFingerprint(tm[i]) for i in ok]
act_fps = [f for f, v in zip(tr_fps, y) if v >= 7.0]
t0 = time.time()
model = lgb.LGBMRegressor(n_estimators=500, learning_rate=0.05, num_leaves=63,
                          random_state=SEED, n_jobs=4, verbose=-1).fit(X, y)
print(f'LightGBM 학습 {time.time()-t0:.1f}초', flush=True)

ALPHABET = sorted(sf.get_semantic_robust_alphabet())


def mutate(selfie):
    toks = list(sf.split_selfies(selfie))
    if not toks:
        return None
    op = random.random()
    i = random.randrange(len(toks))
    if op < 0.4:
        toks[i] = random.choice(ALPHABET)
    elif op < 0.8:
        toks.insert(i, random.choice(ALPHABET))
    elif len(toks) > 4:
        toks.pop(i)
    else:
        toks[i] = random.choice(ALPHABET)
    return ''.join(toks)


def score(mols):
    Xg = np.array([fp_np(m) for m in mols], dtype=np.uint8)
    return model.predict(Xg)


# ---------- 씨앗 ----------
seeds = [r['smiles'] for r in csv.DictReader(open(final_p))]
pop = []
for s in seeds:
    m = Chem.MolFromSmiles(s)
    pop.append((Chem.MolToSmiles(m), sf.encoder(Chem.MolToSmiles(m))))
seed_scores = score([Chem.MolFromSmiles(s) for s, _ in pop])
print(f'씨앗 {len(pop)}개, 예측 활성 {seed_scores.min():.2f}~{seed_scores.max():.2f}', flush=True)

seen = {s: float(v) for (s, _), v in zip(pop, seed_scores)}
current = [(s, e, float(v)) for (s, e), v in zip(pop, seed_scores)]
history = []
t0 = time.time()
for g in range(GENS):
    cand = []
    for smi, selfie, _ in current:
        for _ in range(CHILDREN):
            child = mutate(selfie)
            if child is None:
                continue
            try:
                cs = sf.decoder(child)
            except Exception:
                continue
            m = Chem.MolFromSmiles(cs) if cs else None
            if m is None:
                continue
            c = Chem.MolToSmiles(m)
            if c in seen or not stage1_ok(m):
                continue
            seen[c] = None
            cand.append((c, child, m))
    if cand:
        vals = score([c[2] for c in cand])
        for (c, e, _), v in zip(cand, vals):
            seen[c] = float(v)
        pool = current + [(c, e, float(v)) for (c, e, _), v in zip(cand, vals)]
    else:
        pool = current
    pool.sort(key=lambda t: -t[2])
    current = pool[:POP]
    history.append(dict(gen=g + 1, n_new=len(cand), best=round(current[0][2], 3),
                        median=round(float(np.median([t[2] for t in current])), 3)))
    if (g + 1) % 10 == 0:
        print(f"  {g+1}세대 최고 {current[0][2]:.3f} 중앙 {history[-1]['median']:.3f} "
              f"(누적 {len(seen)}개, {time.time()-t0:.0f}초)", flush=True)
elapsed = time.time() - t0

# ---------- 최종 집단 기록 ----------
rows = []
for smi, _, v in current:
    m = Chem.MolFromSmiles(smi)
    f = MORGAN.GetFingerprint(m)
    rows.append(dict(smiles=smi, pred_lgbm=round(v, 3), QED=round(QED.qed(m), 3),
                     MW=round(Descriptors.MolWt(m), 2), logP=round(Descriptors.MolLogP(m), 3),
                     max_sim_active=round(max(DataStructs.BulkTanimotoSimilarity(f, act_fps)), 3),
                     max_sim_seed=round(max(DataStructs.BulkTanimotoSimilarity(
                         f, [MORGAN.GetFingerprint(Chem.MolFromSmiles(s)) for s in seeds])), 3),
                     is_seed=smi in {Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in seeds}))
out_csv = os.path.join(outdir, 'stage7_ga_population.csv')
assert not os.path.exists(out_csv), out_csv
with open(out_csv, 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
with open(os.path.join(outdir, 'stage7_ga_history.csv'), 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=['gen', 'n_new', 'best', 'median']); w.writeheader(); w.writerows(history)

novel = [r for r in rows if not r['is_seed']]
stats = dict(
    method='STONED-SELFIES 유전 알고리즘 (씨앗 = 6단계 최종 후보 8개, 적합도 = 2a LightGBM 예측 활성)',
    population=POP, generations=GENS, children_per_parent=CHILDREN,
    n_unique_generated=len(seen) - len(seeds),
    n_passed_stage1=sum(1 for v in seen.values() if v is not None) - len(seeds),
    seconds=round(elapsed, 1),
    seed_pred=dict(min=round(float(seed_scores.min()), 3), max=round(float(seed_scores.max()), 3),
                   median=round(float(np.median(seed_scores)), 3)),
    final_pred=dict(best=round(rows[0]['pred_lgbm'], 3),
                    median=round(float(np.median([r['pred_lgbm'] for r in rows])), 3)),
    n_above_library_p99=int(sum(1 for r in rows if r['pred_lgbm'] >= 7.466)),
    n_novel_in_population=len(novel),
    novel_max_sim_active_median=round(float(np.median([r['max_sim_active'] for r in novel])), 3) if novel else None,
    novel_below_085_sim=int(sum(1 for r in novel if r['max_sim_active'] < 0.85)),
)
with open(os.path.join(outdir, 'stage7_ga_stats.json'), 'w') as fh:
    json.dump(stats, fh, ensure_ascii=False, indent=2)
print(json.dumps(stats, ensure_ascii=False, indent=2))
