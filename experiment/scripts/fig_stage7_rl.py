"""fig19: 보상에 넣은 것은 좋아졌고, 넣지 않은 활성은 그대로였다."""
import csv, json, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import koreanize_matplotlib  # noqa

C1, C2, C3, DRUG, INK, INK2, GRID = '#257de0', '#f47230', '#00b894', '#ec4647', '#191919', '#666666', '#d8d8d8'
rl_p, stats_p, lib_p, final_p, out = sys.argv[1:6]

st = json.load(open(stats_p))
pl = np.array([float(r['pred_lgbm']) for r in csv.DictReader(open(rl_p))])
lib = np.array([float(r['lgbm_ecfp4']) for r in csv.DictReader(open(lib_p))])
fin = np.array([float(r['pred_pchembl_mean']) for r in csv.DictReader(open(final_p))])
p99 = float(np.percentile(lib, 99))

plt.rcParams.update({'axes.edgecolor': GRID, 'axes.labelcolor': INK2,
                     'xtick.color': INK2, 'ytick.color': INK2, 'text.color': INK})
fig, (a1, a2) = plt.subplots(1, 2, figsize=(13.5, 4.8))

# --- 왼쪽: 보상에 들어간 것 / 안 들어간 것 ---
labels = ['1단계 필터 통과율\n(보상에 간접 반영)', '예측 활성 7.0 이상 비율\n(보상에 없음)']
series = [('ChEMBL 라이브러리', C1, [41.33, 7.22]),
          ('prior 생성 (목적함수 없음)', C3, [46.39, 4.44]),
          ('RL 생성 (물성·SA 보상)', C2, [st['stage1_pass_rate'] * 100, st['pct_lgbm_ge_7']])]
x = np.arange(2)
for i, (name, col, vals) in enumerate(series):
    off = (i - 1) * 0.27
    a1.bar(x + off, vals, width=0.25, color=col, label=name)
    for xi, v in zip(x, vals):
        a1.text(xi + off, v + 1.2, f'{v:.1f}%', ha='center', fontsize=9.5, color=INK)
a1.set_xticks(x); a1.set_xticklabels(labels, fontsize=10)
a1.set_ylim(0, 95); a1.set_ylabel('해당 분자의 비율 (%)')
a1.set_title('보상에 넣은 것만 좋아졌다', fontsize=12.5, pad=12)
a1.legend(frameon=False, loc='upper right', fontsize=9.5)
a1.spines[['top', 'right']].set_visible(False)
a1.grid(axis='y', color=GRID, lw=0.7); a1.set_axisbelow(True)

# --- 오른쪽: 활성 예측 분포 ---
bins = np.linspace(3.5, 10, 70)
a2.hist(lib, bins=bins, density=True, color=C1, alpha=0.35, label=f'ChEMBL 라이브러리 (n={len(lib):,})')
a2.hist(pl, bins=bins, density=True, color=C2, alpha=0.6, label=f'RL 생성, 1단계 통과 (n={len(pl):,})')
a2.axvline(p99, color=INK2, lw=1.4, ls='--')
a2.text(p99 - 0.12, 0.55, f'라이브러리 상위 1%\n({p99:.2f})', fontsize=9.5, color=INK2,
        va='center', ha='right')
for i, v in enumerate(fin):
    a2.plot([v], [0.025], marker='v', ms=9, color=DRUG,
            label='최종 후보 8개' if i == 0 else None)
a2.set_xlabel('LightGBM 예측 활성 (pChEMBL)'); a2.set_ylabel('밀도'); a2.set_xlim(3.5, 10)
a2.set_title('활성 분포는 라이브러리와 거의 겹친다', fontsize=12.5, pad=12)
a2.legend(frameon=False, loc='upper left', fontsize=9.5)
a2.spines[['top', 'right']].set_visible(False)
a2.grid(axis='y', color=GRID, lw=0.7); a2.set_axisbelow(True)
a2.text(0.5, -0.255, f"모델 3종 중 2개 이상이 7.0을 넘긴 분자는 {len(pl):,}개 중 "
        f"{st['n_consensus_2of3_ge_7']}개", transform=a2.transAxes, ha='center',
        fontsize=10.5, color=DRUG)

plt.tight_layout()
plt.savefig(out, dpi=160, bbox_inches='tight')
print('saved', out)
