"""학습셋 분자가 단계마다 어떻게 걸러지는지 활성·비활성으로 나눠 본다.
활성만 농축되고 비활성은 배경보다도 더 떨어지면, 구조를 외운 것이 아니라 라벨을 배운 것이다."""
import sys
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import koreanize_matplotlib  # noqa

C1, C2 = '#257de0', '#f47230'
INK, INK2, GRID = '#191919', '#666666', '#d8d8d8'
plt.rcParams.update({
    'font.size': 9, 'axes.labelsize': 9, 'axes.titlesize': 10,
    'xtick.labelsize': 8.5, 'ytick.labelsize': 8.5, 'legend.fontsize': 8.5,
    'figure.dpi': 200, 'savefig.dpi': 200, 'savefig.bbox': 'tight',
    'axes.edgecolor': GRID, 'axes.labelcolor': INK, 'text.color': INK,
    'xtick.color': INK2, 'ytick.color': INK2, 'axes.grid': False,
    'font.family': 'NanumGothic', 'axes.unicode_minus': False,
})

# trainset.csv 의 is_active 와 각 단계 통과 목록의 교집합을 직접 센 값
# (단계, 통과 수, 학습셋 활성, 학습셋 비활성)
stages = [('1단계\n1,197,731', 1197731, 2825, 1742),
          ('2a\n26,175',          26175, 1725,   17),
          ('2b\n2,129',            2129, 1451,    2),
          ('3단계\n775',            775,  641,    1),
          ('4b\n120',               120,  105,    0)]
act = [100 * a / n for _, n, a, _ in stages]
ina = [100 * i / n for _, n, _, i in stages]
n_ina = [i for _, _, _, i in stages]

fig, ax = plt.subplots(figsize=(6.2, 3.2))
x = np.arange(len(stages)); w = 0.36
ax.bar(x - w/2, act, width=w, color=C1, zorder=3, label='학습셋 활성 (2,825개)')
ax.bar(x + w/2, ina, width=w, color=C2, zorder=3, label='학습셋 비활성 (1,742개)')
for xi, p in zip(x, act):
    ax.annotate(f'{p:.1f}%', xy=(xi - w/2, p), xytext=(0, 3), textcoords='offset points',
                ha='center', fontsize=8.2, color=C1)
# 비활성은 막대가 보이지 않을 만큼 낮으므로 남은 개수를 함께 적는다
for xi, p, k in zip(x, ina, n_ina):
    ax.annotate(f'{p:.2f}%\n(n={k:,})', xy=(xi + w/2, p), xytext=(0, 3),
                textcoords='offset points', ha='center', fontsize=7.4, color=C2)
ax.axhline(act[0], color=INK2, lw=1.0, ls='--', zorder=4)
ax.annotate(f'출발선 {act[0]:.2f}%', xy=(len(stages) - 0.4, act[0]), xytext=(0, 4),
            textcoords='offset points', ha='right', fontsize=7.8, color=INK2)
ax.set_xticks(x); ax.set_xticklabels([s for s, _, _, _ in stages])
ax.set_ylabel('학습셋 분자가 차지하는 비율')
ax.set_ylim(0, 104)
ax.set_title('활성만 371배 모이고 비활성은 4b에서 사라진다', loc='left', fontsize=9.5)
ax.legend(frameon=False, loc='upper left', bbox_to_anchor=(0.0, 0.97))
ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
ax.grid(axis='y', color=GRID, lw=0.6, alpha=0.7); ax.set_axisbelow(True)
fig.tight_layout()
fig.savefig(sys.argv[1])
print('saved', sys.argv[1], 'act', [round(p,2) for p in act], 'ina', [round(p,2) for p in ina])
