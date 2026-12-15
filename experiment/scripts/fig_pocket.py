"""fig20: 최종 후보 8개가 올라파립 결정 구조와 같은 자리를 쓴다."""
import csv, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import koreanize_matplotlib  # noqa

C1, C2, DRUG, INK, INK2, GRID = '#257de0', '#f47230', '#ec4647', '#191919', '#666666', '#d8d8d8'
src, out = sys.argv[1:3]
rows = list(csv.DictReader(open(src)))
order = ([r for r in rows if r['group'] == '결정 구조'] +
         sorted([r for r in rows if r['group'] == '최종후보'], key=lambda r: r['ligand']) +
         [r for r in rows if r['group'] == '승인약물'])
NAME = {'CHEMBL521686': '올라파립', 'CHEMBL1094636': '니라파립',
        'CHEMBL1173055': '루카파립', 'CHEMBL3137320': '탈라조파립'}
labels = [NAME.get(r['ligand'], r['ligand']).replace('올라파립 결정 구조 (09L)', '올라파립 결정 구조')
          for r in order]
labels[0] = '올라파립 결정 구조'

cols = [('Gly863\n수소결합', 'Gly863_hbond'), ('Ser904\n수소결합', 'Ser904_hbond'),
        ('Tyr907\n스태킹', 'Tyr907_stacking'), ('Tyr896\n스태킹', 'Tyr896_stacking'),
        ('His862\n접촉', 'His862_contact'), ('Ala898\n접촉', 'Ala898_contact')]
M = np.array([[1.0 if r[k] == 'True' else 0.0 for _, k in cols] for r in order])

plt.rcParams.update({'axes.edgecolor': GRID, 'axes.labelcolor': INK2,
                     'xtick.color': INK2, 'ytick.color': INK2, 'text.color': INK})
fig, (a1, a2) = plt.subplots(1, 2, figsize=(14, 5.4), gridspec_kw={'width_ratios': [1.15, 1]})

cmap = LinearSegmentedColormap.from_list('x', ['#f2f5f8', C1])
a1.imshow(M, cmap=cmap, vmin=0, vmax=1, aspect='auto')
a1.set_xticks(range(len(cols))); a1.set_xticklabels([c for c, _ in cols], fontsize=9.5)
a1.set_yticks(range(len(order))); a1.set_yticklabels(labels, fontsize=10)
for i in range(len(order)):
    for j in range(len(cols)):
        a1.text(j, i, '있음' if M[i, j] else '없음', ha='center', va='center',
                fontsize=10, color='white' if M[i, j] else INK2)
for i in range(len(order) + 1):
    a1.axhline(i - 0.5, color='white', lw=2)
for j in range(len(cols) + 1):
    a1.axvline(j - 0.5, color='white', lw=2)
a1.axhline(0.5, color=INK, lw=1.6)
a1.axhline(8.5, color=INK, lw=1.6)
a1.set_title('후보 8개 전부 결정 구조와 같은 접촉을 만든다', fontsize=12.5, pad=12)
a1.tick_params(length=0)
for sp in a1.spines.values():
    sp.set_visible(False)

# 오른쪽: 앵커 수소결합 거리
g = [float(r['Gly863_dist']) for r in order]
sv = [float(r['Ser904_dist']) for r in order]
yy = np.arange(len(order))[::-1]
a2.barh(yy + 0.19, g, height=0.33, color=C1, label='Gly863 수소결합 거리')
a2.barh(yy - 0.19, sv, height=0.33, color=C2, label='Ser904 수소결합 거리')
a2.axvline(3.5, color=DRUG, lw=1.6, ls='--')
a2.text(6.3, len(order) - 0.75, '수소결합 판정 기준 3.5', fontsize=9.5, color=DRUG, va='top')
for y, a, b in zip(yy, g, sv):
    a2.text(a + 0.12, y + 0.19, f'{a:.2f}', va='center', fontsize=9, color=INK)
    a2.text(b + 0.12, y - 0.19, f'{b:.2f}', va='center', fontsize=9, color=INK)
a2.set_yticks(yy); a2.set_yticklabels(labels, fontsize=10)
a2.set_xlim(0, 11.2); a2.set_xlabel('중원자 사이 거리 (옹스트롬)')
a2.set_title('루카파립과 탈라조파립 포즈만 앵커를 놓쳤다', fontsize=12.5, pad=12)
a2.legend(frameon=False, loc='lower right', fontsize=9.5)
a2.spines[['top', 'right']].set_visible(False)
a2.grid(axis='x', color=GRID, lw=0.7); a2.set_axisbelow(True)

plt.tight_layout()
plt.savefig(out, dpi=160, bbox_inches='tight')
print('saved', out)
