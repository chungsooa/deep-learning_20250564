"""fig18: SELFIES 유전 알고리즘이 점수는 올렸지만 모델을 속였다."""
import csv, json, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import koreanize_matplotlib  # noqa

C1, C2, C3, DRUG, INK, INK2, GRID = '#257de0', '#f47230', '#00b894', '#ec4647', '#191919', '#666666', '#d8d8d8'
hist_p, pop_p, cross_p, out = sys.argv[1:5]

hist = list(csv.DictReader(open(hist_p)))
cc = json.load(open(cross_p))
pop = list(csv.DictReader(open(pop_p)))

plt.rcParams.update({'axes.edgecolor': GRID, 'axes.labelcolor': INK2,
                     'xtick.color': INK2, 'ytick.color': INK2, 'text.color': INK})
fig, (a1, a2) = plt.subplots(1, 2, figsize=(13.5, 4.6))

g = [int(r['gen']) for r in hist]
best = [float(r['best']) for r in hist]
med = [float(r['median']) for r in hist]
seed_med = cc['seeds']['lgbm_median']
a1.plot(g, best, color=C2, lw=2, label='집단 최고')
a1.plot(g, med, color=C1, lw=2, label='집단 중앙값')
a1.axhline(seed_med, color=INK2, lw=1.4, ls='--')
a1.text(1, seed_med - 0.12, f'씨앗 8개의 중앙값 {seed_med:.2f}', fontsize=9.5, color=INK2, va='top')
a1.set_xlabel('세대'); a1.set_ylabel('LightGBM 예측 활성 (pChEMBL)')
a1.set_title('적합도로 쓴 점수는 40세대 만에 0.9 올랐다', fontsize=12, pad=12)
a1.legend(frameon=False, loc='lower right', fontsize=10)
a1.spines[['top', 'right']].set_visible(False)
a1.grid(color=GRID, lw=0.7); a1.set_axisbelow(True)

names = ['LightGBM\n(적합도로 씀)', 'RandomForest\n(안 씀)', 'Tanimoto k-NN\n(안 씀)']
sv = [cc['seeds']['lgbm_median'], cc['seeds']['rf_median'], cc['seeds']['knn_median']]
gv = [cc['ga']['lgbm_median'], cc['ga']['rf_median'], cc['ga']['knn_median']]
x = np.arange(3)
a2.bar(x - 0.19, sv, width=0.36, color=C1, label='씨앗 (최종 후보 8개)')
a2.bar(x + 0.19, gv, width=0.36, color=C2, label='GA 최종 집단 100개')
for xi, s, gg in zip(x, sv, gv):
    a2.text(xi - 0.19, s + 0.05, f'{s:.2f}', ha='center', fontsize=10, color=INK)
    a2.text(xi + 0.19, gg + 0.05, f'{gg:.2f}', ha='center', fontsize=10, color=INK)
    a2.annotate(f'+{gg-s:.2f}', xy=(xi, max(s, gg) + 0.38), ha='center',
                fontsize=10, color=C2 if gg - s > 0.5 else INK2, weight='bold')
a2.set_xticks(x); a2.set_xticklabels(names, fontsize=10)
a2.set_ylim(7.0, 9.6); a2.set_ylabel('예측 활성 중앙값 (pChEMBL)')
a2.set_title('적합도로 쓴 모델만 올랐다 — 모델을 속인 것', fontsize=12, pad=12)
a2.legend(frameon=False, loc='upper right', fontsize=9.5)
a2.spines[['top', 'right']].set_visible(False)
a2.grid(axis='y', color=GRID, lw=0.7); a2.set_axisbelow(True)
a2.set_xlabel(f"합성 난이도 SA도 {cc['seeds']['sa_median']:.2f} → {cc['ga']['sa_median']:.2f}로 나빠졌다 "
              f"(100개 중 {cc['ga']['sa_over_45']}개가 기준 4.5 초과)", fontsize=10.5, color=DRUG, labelpad=10)

plt.tight_layout()
plt.savefig(out, dpi=160, bbox_inches='tight')
print('saved', out)
