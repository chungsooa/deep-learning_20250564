"""단계가 진행될수록 '이미 알려진 PARP1 활성 분자'의 비율이 어떻게 변하는지."""
import json, sys
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import koreanize_matplotlib  # noqa

C1, C2 = '#257de0', '#f47230'
INK, INK2, GRID, DRUG = '#191919', '#666666', '#d8d8d8', '#ec4647'
plt.rcParams.update({
    'font.size': 9, 'axes.labelsize': 9, 'axes.titlesize': 10,
    'xtick.labelsize': 8.5, 'ytick.labelsize': 8.5, 'legend.fontsize': 8.5,
    'figure.dpi': 200, 'savefig.dpi': 200, 'savefig.bbox': 'tight',
    'axes.edgecolor': GRID, 'axes.labelcolor': INK, 'text.color': INK,
    'xtick.color': INK2, 'ytick.color': INK2, 'axes.grid': False,
    'font.family': 'NanumGothic', 'axes.unicode_minus': False,
})

# 개수는 02_qsar/trainset.csv와 각 단계 통과 목록의 교집합을 직접 센 값 (2026-12-16 재검증)
stages = [('1단계\n1,197,731', 4567, 1197731),
          ('2a\n26,175', 1742, 26175),
          ('2b\n2,129', 1453, 2129),
          ('3단계\n775', 642, 775),
          ('4b\n120', 105, 120)]
pct = [100 * k / n for _, k, n in stages]
base = pct[0]

fig, ax = plt.subplots(figsize=(5.4, 3.1))
x = np.arange(len(stages))
ax.bar(x, pct, width=0.6, color=[C1] * (len(stages) - 1) + [C2], zorder=3)
for xi, p in zip(x, pct):
    ax.annotate(f'{p:.1f}%', xy=(xi, p), xytext=(0, 3), textcoords='offset points',
                ha='center', fontsize=8.4)
ax.axhline(base, color=INK2, lw=1.1, ls='--', zorder=4)
ax.annotate(f'출발선 {base:.2f}%', xy=(len(stages) - 0.45, base), xytext=(0, 5),
            textcoords='offset points', ha='right', fontsize=8, color=INK2)
ax.set_xticks(x); ax.set_xticklabels([s for s, _, _ in stages])
ax.set_ylabel('2a 학습에 쓴 PARP1 분자의 비율')
ax.set_ylim(0, 100)
ax.set_title('단계가 진행될수록 학습에 쓴 분자가 모인다 (약 230배 농축)', loc='left', fontsize=9.5)
ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
ax.grid(axis='y', color=GRID, lw=0.6, alpha=0.7); ax.set_axisbelow(True)
fig.tight_layout()
fig.savefig(sys.argv[1])
print('saved', sys.argv[1], [round(p,2) for p in pct])
