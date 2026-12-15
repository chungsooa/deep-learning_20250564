"""fig17: REINVENT 4 prior가 생성한 분자를 파이프라인에 재통과시킨 결과."""
import csv, json, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import koreanize_matplotlib  # noqa

C1, C2, DRUG, INK, INK2, GRID = '#257de0', '#f47230', '#ec4647', '#191919', '#666666', '#d8d8d8'
gen_csv, stats_json, lib_csv, final_csv, out = sys.argv[1:6]

st = json.load(open(stats_json))
gen = list(csv.DictReader(open(gen_csv)))
gp = np.array([float(r['pred_lgbm']) for r in gen])
lib = np.array([float(r['lgbm_ecfp4']) for r in csv.DictReader(open(lib_csv))])
fin = np.array([float(r['pred_pchembl_mean']) for r in csv.DictReader(open(final_csv))])
p99 = float(np.percentile(lib, 99))

plt.rcParams.update({'axes.edgecolor': GRID, 'axes.labelcolor': INK2,
                     'xtick.color': INK2, 'ytick.color': INK2, 'text.color': INK})
fig, (a1, a2) = plt.subplots(1, 2, figsize=(13.5, 4.6))

# --- 왼쪽: 1단계 통과율과 활성 예측 상위 비율 비교 ---
labels = ['1단계 필터 통과', '예측 활성 7.0 이상', '라이브러리 상위 1% 이상']
gen_v = [st['stage1_pass_rate'] * 100, st['n_pred_ge_7'] / st['n_stage1_passed'] * 100, 0.0]
lib_v = [41.33, 7.22, 1.0]
yy = np.arange(3)[::-1]
a1.barh(yy + 0.18, gen_v, height=0.33, color=C2, label='생성 분자 (prior)')
a1.barh(yy - 0.18, lib_v, height=0.33, color=C1, label='ChEMBL 라이브러리')
for y, g, l in zip(yy, gen_v, lib_v):
    a1.text(g + 1.2, y + 0.18, f'{g:.1f}%', va='center', fontsize=10, color=INK)
    a1.text(l + 1.2, y - 0.18, f'{l:.1f}%', va='center', fontsize=10, color=INK)
a1.set_yticks(yy); a1.set_yticklabels(labels)
a1.set_xlim(0, 62); a1.set_xlabel('해당 분자의 비율 (%)')
a1.set_title('물성은 통과했지만 활성 예측에서는 이기지 못했다', fontsize=12, pad=12)
a1.legend(frameon=False, loc='lower right', fontsize=10)
a1.spines[['top', 'right']].set_visible(False)
a1.grid(axis='x', color=GRID, lw=0.7); a1.set_axisbelow(True)

# --- 오른쪽: 예측 활성 분포 비교 ---
bins = np.linspace(3.5, 10, 70)
a2.hist(lib, bins=bins, density=True, color=C1, alpha=0.35, label=f'ChEMBL 라이브러리 (n={len(lib):,})')
a2.hist(gp, bins=np.linspace(3.5, 10, 27), density=True, color=C2, alpha=0.7, label=f'생성 분자 (n={len(gp)})')
a2.axvline(p99, color=INK2, lw=1.4, ls='--')
a2.text(p99 - 0.12, 0.62, f'라이브러리 상위 1%\n({p99:.2f})', fontsize=9.5, color=INK2,
        va='center', ha='right')
for i, v in enumerate(fin):
    a2.plot([v], [0.03], marker='v', ms=9, color=DRUG,
            label='최종 후보 8개' if i == 0 else None)
a2.set_xlabel('LightGBM 예측 활성 (pChEMBL)'); a2.set_ylabel('밀도')
a2.set_xlim(3.5, 10)
a2.set_title('생성 분자는 라이브러리 상위 1%에 하나도 들지 못했다', fontsize=12, pad=12)
a2.legend(frameon=False, loc='upper left', fontsize=9.5)
a2.spines[['top', 'right']].set_visible(False)
a2.grid(axis='y', color=GRID, lw=0.7); a2.set_axisbelow(True)

plt.tight_layout()
plt.savefig(out, dpi=160, bbox_inches='tight')
print('saved', out)
