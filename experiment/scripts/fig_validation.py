"""도킹 검증셋 enrichment 그림. 수치는 validation_docking_stats.json과 library_score_stats.json에서 읽는다."""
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

ranked = list(csv.DictReader(open(sys.argv[1])))
vstats = json.load(open(sys.argv[2]))
qstats = json.load(open(sys.argv[3]))
NAME = {'CHEMBL521686': '올라파립', 'CHEMBL1094636': '니라파립',
        'CHEMBL1173055': '루카파립', 'CHEMBL3137320': '탈라조파립'}

fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.2))

# A. 디코이 점수 분포 + 승인 약물 위치
ax = axes[0]
dec = [float(r['vina_best']) for r in ranked if r['label'] == 'decoy']
ax.hist(dec, bins=36, color='#b9d3f4', zorder=2, label=f'디코이 {len(dec)}개')
ax.set_ylim(top=ax.get_ylim()[1] * 1.35)
top = ax.get_ylim()[1]
for k, a in enumerate(sorted(vstats['actives'], key=lambda d: d['vina_best'])):
    ax.axvline(a['vina_best'], color=DRUG, lw=1.4, zorder=4)
    ax.annotate(f"{NAME[a['chembl_id']]} {a['percentile']:.1f}%",
                xy=(a['vina_best'], top * (0.96 - 0.085 * k)),
                xytext=(4, 0), textcoords='offset points',
                ha='left', va='center', color=DRUG, fontsize=7.6)
ax.set_xlabel('Vina 결합에너지 (kcal/mol)')
ax.set_ylabel('화합물 수')
ax.set_title(f"도킹 점수만으로는 승인 약물을 다 못 올린다 (AUC {vstats['roc_auc']:.2f})",
             loc='left', fontsize=9)
tidy(ax)

# B. 같은 약물, 2a QSAR 순위 vs 4a 도킹 순위
ax = axes[1]
dock = {a['chembl_id']: a['percentile'] for a in vstats['actives']}
qsar = {d['chembl_id']: d['lgbm_top_pct'] for d in qstats['holdout_drug_ranks']}
ids = sorted(dock, key=lambda c: dock[c])
y = np.arange(len(ids))[::-1]
ax.scatter([qsar[c] for c in ids], y, s=42, color=C1, zorder=4, label='2a QSAR (LightGBM)')
ax.scatter([dock[c] for c in ids], y, s=42, color=C2, zorder=4, label='4a 도킹 (Vina)')
for yi, c in zip(y, ids):
    ax.plot([qsar[c], dock[c]], [yi, yi], color=GRID, lw=1.6, zorder=3)
    ax.annotate(f'{dock[c]:.1f}%', xy=(dock[c], yi), xytext=(7, 0),
                textcoords='offset points', va='center', fontsize=7.8, color=C2)
    ax.annotate(f'{qsar[c]:.3f}%', xy=(qsar[c], yi), xytext=(0, 9),
                textcoords='offset points', va='bottom', ha='center', fontsize=7.8, color=C1)
ax.set_xscale('log')
ax.set_xlim(0.0018, 600)
ax.set_xticks([0.01, 0.1, 1, 10, 100])
ax.set_xticklabels(['0.01%', '0.1%', '1%', '10%', '100%'])
ax.minorticks_off()
ax.set_yticks(y); ax.set_yticklabels([NAME[c] for c in ids])
ax.set_ylim(-0.55, len(ids) - 1 + 0.62)
ax.set_xlabel('상위 몇 %에 들었나 (왼쪽일수록 좋음)')
ax.set_title('같은 약물을 두 단계가 어떻게 매겼나', loc='left', fontsize=9)
ax.legend(loc='upper right', frameon=False, bbox_to_anchor=(1.0, 1.02))
tidy(ax, axis='x')

fig.tight_layout()
fig.savefig(sys.argv[4])
print('saved', sys.argv[4])
