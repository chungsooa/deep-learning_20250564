"""4b 재채점 그림: 두 스코어링 함수의 일치도와, 합의 선별이 큰 분자만 고른 건 아닌지 점검."""
import csv, json, sys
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
    if axis:
        ax.grid(axis=axis, color=GRID, lw=0.6, alpha=0.7); ax.set_axisbelow(True)

rows = list(csv.DictReader(open(sys.argv[1])))
st = json.load(open(sys.argv[2]))
vina = np.array([float(r['vina_best']) for r in rows])
vdo = np.array([float(r['vinardo_affinity']) for r in rows])
le = np.array([float(r['ligand_efficiency']) for r in rows])
rank = np.array([int(r['stage4b_rank']) for r in rows])
sel = rank <= 120

fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.2))

ax = axes[0]
ax.scatter(vina[~sel], vdo[~sel], s=9, color='#c9c9c9', alpha=0.55, linewidths=0, zorder=3,
           label=f'탈락 {int((~sel).sum())}개')
ax.scatter(vina[sel], vdo[sel], s=11, color=C1, alpha=0.85, linewidths=0, zorder=4,
           label='합의 상위 120개')
ax.annotate(f"r = {st['pearson_vina_vs_vinardo']:.2f}\n각자 상위 120개의 겹침 {st['top120_overlap_pct']:.0f}%",
            xy=(0.03, 0.95), xycoords='axes fraction', va='top', fontsize=8.2)
ax.set_xlabel('Vina 점수 (kcal/mol)')
ax.set_ylabel('Vinardo 점수 (kcal/mol)')
ax.set_title('두 스코어링 함수는 많이 겹친다', loc='left')
ax.legend(loc='lower right', frameon=False)
tidy(ax, axis='both')

ax = axes[1]
bins = np.linspace(le.min(), le.max(), 30)
ax.hist(le, bins=bins, color='#d9d9d9', zorder=3, label=f'후보 775개 전체')
ax.hist(le[sel], bins=bins, color=C2, zorder=4, label='합의 상위 120개')
ax.axvline(le.mean(), color=INK2, lw=1.2, ls='--', zorder=5)
ax.annotate(f'전체 평균 {le.mean():.2f}', xy=(le.mean(), ax.get_ylim()[1]*0.96),
            xytext=(5, 0), textcoords='offset points', va='top', fontsize=8, color=INK2)
ax.annotate(f'상위 120개 평균 {le[sel].mean():.2f}', xy=(0.97, 0.62), xycoords='axes fraction',
            ha='right', va='top', fontsize=8.2, color=C2)
ax.set_xlabel('리간드 효율 (크기로 나눈 결합력)')
ax.set_ylabel('후보 수')
ax.set_title('합의가 큰 분자만 고른 건 아닌지 점검', loc='left')
ax.legend(loc='upper left', frameon=False)
tidy(ax)

fig.tight_layout()
fig.savefig(sys.argv[3])
print('saved', sys.argv[3], '| LE 전체', round(le.mean(),3), '| LE 상위120', round(le[sel].mean(),3))
