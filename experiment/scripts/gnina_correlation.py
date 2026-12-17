"""GNINA CNN 재채점 결과와 Vina·Vinardo의 순위 상관을 구한다.

대상은 4b를 통과한 120개다(gnina_rescore.csv 의 set 열에 4b120 이 들어간 행).
승인 약물만 있는 행(set=drug)은 상관 계산에서 뺀다. 올라파립은 4b 120개 안에도
있어 set 이 '4b120+drug' 이며, 120개의 하나로 포함한다.

Vina–Vinardo 는 두 가지 수치를 쓴다.
  r (Pearson)   : 점수 자체의 선형 상관. 보고서 6절의 r = 0.843 이 이 값이다.
  rho (Spearman): 순위 상관. GNINA 와 비교할 때 쓰는 값이다.
계열이 다른 점수 함수는 값의 단위가 달라 순위로만 비교한다.

사용: python3 scripts/gnina_correlation.py
"""
import csv, os, math

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
g = {r['chembl_id']: r for r in csv.DictReader(
        open(os.path.join(HERE, '04_docking/gnina_rescore.csv'), encoding='utf-8'))
     if '4b120' in r['set']}
b = {r['chembl_id']: r for r in csv.DictReader(
        open(os.path.join(HERE, '04_docking/stage4b_top120.csv'), encoding='utf-8'))}
ids = [c for c in b if c in g]
print(f'대상 {len(ids)}개 (4b 통과 120개 중 GNINA 성공분)')

def ranks(v):
    order = sorted(range(len(v)), key=lambda i: v[i])
    r = [0] * len(v)
    for pos, i in enumerate(order): r[i] = pos + 1
    return r

def pearson(x, y):
    n = len(x); mx, my = sum(x)/n, sum(y)/n
    num = sum((a-mx)*(c-my) for a, c in zip(x, y))
    den = math.sqrt(sum((a-mx)**2 for a in x) * sum((c-my)**2 for c in y))
    return num/den

def spearman(x, y):
    return pearson(ranks(x), ranks(y))

vina    = [float(b[c]['vina_best']) for c in ids]
vinardo = [float(b[c]['vinardo_affinity']) for c in ids]
# CNNaffinity 는 클수록 좋고 Vina 는 작을수록 좋으므로 부호를 맞춘다
cnn     = [-float(g[c]['cnnaffinity']) for c in ids]

print(f'  Vina  - Vinardo   r   = {pearson(vina, vinardo):+.3f}   (점수, 같은 경험적 계열)')
print(f'  Vina  - Vinardo   rho = {spearman(vina, vinardo):+.3f}   (순위)')
print(f'  Vina  - GNINA CNN rho = {spearman(vina, cnn):+.3f}   (계열이 다름)')
print(f'  Vinardo - GNINA   rho = {spearman(vinardo, cnn):+.3f}')
