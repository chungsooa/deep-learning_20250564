"""계산 비용과 성능을 한 장에. 왼쪽: 분자당 비용의 스케일 차이. 오른쪽: 비싼 모델이 이기지 않았다."""
import sys
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import koreanize_matplotlib  # noqa

C1, C2, C3 = '#257de0', '#f47230', '#00b894'
INK, INK2, GRID = '#191919', '#666666', '#d8d8d8'
plt.rcParams.update({
    'font.size': 9, 'axes.labelsize': 9, 'axes.titlesize': 10,
    'xtick.labelsize': 8.5, 'ytick.labelsize': 8.5, 'legend.fontsize': 8.2,
    'figure.dpi': 200, 'savefig.dpi': 200, 'savefig.bbox': 'tight',
    'axes.edgecolor': GRID, 'axes.labelcolor': INK, 'text.color': INK,
    'xtick.color': INK2, 'ytick.color': INK2, 'axes.grid': False,
    'font.family': 'NanumGothic', 'axes.unicode_minus': False,
})

# (이름, 분자당 초, 계열)  — 전부 experiment/model_timing.md 의 실측값
COST = [
    ('RDKit 규칙 필터',        1/8052.1, '규칙'),
    ('QSAR 추론 3종',          1/715.0,  '학습 모델'),
    ('MPNN 용해도 추론',       7.8/2129, '학습 모델'),
    ('ADMET-AI (41 지표)',     1/48.8,   '학습 모델'),
    ('Vina·Vinardo 재채점',    20*60/775, '물리 기반'),
    ('Vina 도킹 (포즈 생성)',  7.8,      '물리 기반'),
]
COLOR = {'규칙': '#9e9e9e', '학습 모델': C1, '물리 기반': C2}

# (이름, CV 초, ROC-AUC, 계열)
PERF = [
    ('Tanimoto k-NN', 4.5, 0.896, '유사도'),
    ('RandomForest', 4.8, 0.904, '고전 ML'),
    ('LightGBM', 6.3, 0.912, '고전 ML'),
    ('SVM (RBF)', 63.9, 0.916, '고전 ML'),
    ('Chemprop D-MPNN', 17.5*60, 0.879, '딥러닝'),
    ('ChemBERTa-2', 40.7*60, 0.719, '딥러닝'),
]
PCOLOR = {'유사도': '#9e9e9e', '고전 ML': C1, '딥러닝': C2}

fig, axes = plt.subplots(1, 2, figsize=(8.2, 3.4))

ax = axes[0]
ys = np.arange(len(COST))[::-1]
for y, (name, c, fam) in zip(ys, COST):
    ax.plot([min(x[1] for x in COST) * 0.45, c], [y, y], color=GRID, lw=1.2, zorder=2)
    ax.scatter([c], [y], s=58, color=COLOR[fam], zorder=4)
    lab = f'{c*1000:.2f} ms' if c < 1 else f'{c:.1f} s'
    ax.annotate(lab, xy=(c, y), xytext=(9, 0), textcoords='offset points',
                va='center', fontsize=8.2)
ax.set_xscale('log')
ax.set_xlim(min(x[1] for x in COST) * 0.4, 60)
ax.set_xticks([1e-4, 1e-3, 1e-2, 1e-1, 1, 10])
ax.set_xticklabels(['0.1 ms', '1 ms', '10 ms', '0.1 s', '1 s', '10 s'])
ax.minorticks_off()
ax.set_yticks(ys); ax.set_yticklabels([n for n, _, _ in COST])
ax.set_xlabel('분자 하나를 처리하는 데 걸린 시간 (로그 눈금)')
ax.set_title('가장 싼 단계와 가장 비싼 단계가 약 65,000배', loc='left', fontsize=9.5)
ax.set_ylim(-0.6, len(COST) - 0.4)
for fam, col in COLOR.items():
    ax.scatter([], [], s=50, color=col, label=fam)
ax.legend(loc='upper right', frameon=False)
ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
ax.grid(axis='x', color=GRID, lw=0.6, alpha=0.7); ax.set_axisbelow(True)

ax = axes[1]
for name, sec, auc, fam in PERF:
    ax.scatter([sec], [auc], s=70, color=PCOLOR[fam], zorder=4)
off = {'Tanimoto k-NN': (0, -16), 'RandomForest': (-4, 12), 'LightGBM': (7, -13),
       'SVM (RBF)': (0, 11), 'Chemprop D-MPNN': (0, 11), 'ChemBERTa-2': (-6, 3)}
ha = {'RandomForest': 'left', 'LightGBM': 'left', 'ChemBERTa-2': 'right'}
for name, sec, auc, fam in PERF:
    ax.annotate(name, xy=(sec, auc), xytext=off[name], textcoords='offset points',
                ha=ha.get(name, 'center'), fontsize=8.2)
ax.set_xscale('log')
ax.set_xlim(2.6, 9000)
ax.set_ylim(0.68, 0.95)
ax.set_xticks([10, 60, 600, 3600])
ax.set_xticklabels(['10초', '1분', '10분', '1시간'])
ax.minorticks_off()
ax.set_xlabel('학습·교차검증에 쓴 시간 (로그 눈금)')
ax.set_ylabel('활성 예측 ROC-AUC (scaffold 분할)')
ax.set_title('더 오래 돌린 모델이 더 잘하지 않았다', loc='left', fontsize=9.5)
for fam, col in PCOLOR.items():
    ax.scatter([], [], s=50, color=col, label=fam)
ax.legend(loc='lower left', frameon=False)
ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
ax.grid(color=GRID, lw=0.6, alpha=0.7); ax.set_axisbelow(True)

fig.tight_layout()
fig.savefig(sys.argv[1])
print('saved', sys.argv[1], '| 비용 배수:', round(7.8 / (1/8052.1)))
