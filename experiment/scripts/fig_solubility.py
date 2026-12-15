"""용해도 모델 교차 확인 그림."""
import csv, json, sys
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import koreanize_matplotlib  # noqa

C1, C2, C3 = '#257de0', '#f47230', '#00b894'
INK, INK2, GRID = '#191919', '#666666', '#d8d8d8'
plt.rcParams.update({
    'font.size': 9, 'axes.labelsize': 9, 'axes.titlesize': 10,
    'xtick.labelsize': 8.5, 'ytick.labelsize': 8.5, 'legend.fontsize': 8.5,
    'figure.dpi': 200, 'savefig.dpi': 200, 'savefig.bbox': 'tight',
    'axes.edgecolor': GRID, 'axes.labelcolor': INK, 'text.color': INK,
    'xtick.color': INK2, 'ytick.color': INK2, 'axes.grid': False,
    'font.family': 'NanumGothic', 'axes.unicode_minus': False,
})

rows = list(csv.DictReader(open(sys.argv[1])))
st = json.load(open(sys.argv[2]))
A = np.array([float(r['logS_admet_ai']) for r in rows])
G = np.array([float(r['logS_mpnn_esol']) for r in rows])

fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.1))

ax = axes[0]
names = ['Delaney 경험식\n(학습 없음)', 'MLP\n(RDKit 특성 6개)', 'MPNN\n(Chemprop GNN)']
vals = [st['rmse_esol_test']['Delaney 경험식'],
        st['rmse_esol_test']['MLP(RDKit 6특성)'],
        st['rmse_esol_test']['MPNN(Chemprop)']]
secs = ['-', '1초', '26초']
x = np.arange(3)
ax.bar(x, vals, width=0.58, color=['#bdbdbd', C1, C3], zorder=3)
ax.set_ylim(0, max(vals) * 1.3)
for xi, v, s in zip(x, vals, secs):
    ax.annotate(f'{v:.2f}', xy=(xi, v), xytext=(0, 3), textcoords='offset points',
                ha='center', fontsize=8.6)
    ax.annotate(f'학습 {s}', xy=(xi, 0), xytext=(0, 6), textcoords='offset points',
                ha='center', fontsize=7.8, color='white')
ax.set_xticks(x); ax.set_xticklabels(names)
ax.set_ylabel('ESOL 예측 오차 RMSE (log S)')
ax.set_title('무거운 GNN이 6개 특성 MLP를 못 이긴다', loc='left', fontsize=9.5)
ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
ax.grid(axis='y', color=GRID, lw=0.6, alpha=0.7); ax.set_axisbelow(True)

ax = axes[1]
ax.scatter(A, G, s=7, color=C2, alpha=0.35, linewidths=0, zorder=3)
ax.axvline(-5, color=INK2, lw=1.0, ls='--', zorder=4)
ax.axhline(-5, color=INK2, lw=1.0, ls='--', zorder=4)
agree = st['filter_agreement_pct']['ADMET-AI vs MPNN']
ax.annotate(f"r = {st['pearson']['ADMET-AI vs MPNN']:.2f}\nlogS -5 기준 판정 일치 {agree:.0f}%",
            xy=(0.03, 0.05), xycoords='axes fraction', va='bottom', fontsize=8.2)
ax.set_xlabel('ADMET-AI 예측 logS')
ax.set_ylabel('MPNN(ESOL) 예측 logS')
ax.set_title('같은 분자, 다른 용해도 모델 (후보 2,129개)', loc='left', fontsize=9.5)
ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
ax.grid(color=GRID, lw=0.6, alpha=0.7); ax.set_axisbelow(True)

fig.tight_layout()
fig.savefig(sys.argv[3])
print('saved', sys.argv[3])
