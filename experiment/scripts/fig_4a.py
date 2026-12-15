"""4a 도킹 결과 그림. 수치는 전부 stage4a_results.csv에서 읽는다."""
import csv, sys, statistics, math
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import koreanize_matplotlib  # noqa

C1, C2, C3 = '#257de0', '#f47230', '#00b894'
INK, INK2, GRID, DRUG = '#191919', '#666666', '#d8d8d8', '#ec4647'
plt.rcParams.update({
    'font.size': 9, 'axes.labelsize': 9, 'axes.titlesize': 10,
    'xtick.labelsize': 8.5, 'ytick.labelsize': 8.5, 'legend.fontsize': 8.5,
    'figure.dpi': 200, 'savefig.dpi': 200, 'savefig.bbox': 'tight',
    'axes.edgecolor': GRID, 'axes.labelcolor': INK, 'text.color': INK,
    'xtick.color': INK2, 'ytick.color': INK2, 'axes.grid': False,
    'font.family': 'NanumGothic', 'axes.unicode_minus': False,
})

def tidy(ax, axis='y'):
    ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
    ax.grid(axis=axis, color=GRID, lw=0.6, alpha=0.7); ax.set_axisbelow(True)

rows = list(csv.DictReader(open(sys.argv[1])))
vb = np.array([float(r['vina_best']) for r in rows])
ha = np.array([int(r['heavy_atoms']) for r in rows])
le = np.array([float(r['ligand_efficiency']) for r in rows])
OLA = -13.48

fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.0))

ax = axes[0]
ax.hist(vb, bins=34, color=C1, zorder=3)
ax.set_ylim(top=ax.get_ylim()[1]*1.28)
ax.axvline(OLA, color=DRUG, lw=1.6, zorder=4)
n_better = int((vb < OLA).sum())
ax.annotate(f'올라파립 재도킹 {OLA}\n이보다 좋은 후보 {n_better}개',
            xy=(0.98, 0.98), xycoords='axes fraction',
            ha='right', va='top', color=DRUG, fontsize=8.2)
ax.set_xlabel('Vina 최상위 포즈 결합에너지 (kcal/mol)')
ax.set_ylabel('후보 수')
ax.set_title(f'4a 도킹 점수 분포 (n={len(rows)})', loc='left')
tidy(ax)

ax = axes[1]
ax.scatter(ha, vb, s=9, color=C2, alpha=0.45, linewidths=0, zorder=3)
b, a = np.polyfit(ha, vb, 1)
xs = np.array([ha.min(), ha.max()])
ax.plot(xs, a + b*xs, color=INK, lw=1.4, zorder=4)
r = np.corrcoef(ha, vb)[0, 1]
ax.annotate(f'r = {r:.2f}\n점수가 분자 크기를 따라간다',
            xy=(0.03, 0.06), xycoords='axes fraction', ha='left', va='bottom', fontsize=8.2)
ax.set_xlabel('중원자 수')
ax.set_ylabel('Vina 결합에너지 (kcal/mol)')
ax.set_title('도킹 점수의 크기 편향', loc='left')
tidy(ax, axis='both')

fig.tight_layout()
fig.savefig(sys.argv[2])
print('saved', sys.argv[2], '| r =', round(r,3), '| n_better =', n_better,
      '| LE mean', round(le.mean(),3))
