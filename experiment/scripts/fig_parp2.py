"""fig21: PARP2 선택성 분석 — 양성 대조군 검증을 통과하지 못했다."""
import csv, json, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import koreanize_matplotlib  # noqa

C1, C2, DRUG, INK, INK2, GRID = '#257de0', '#f47230', '#ec4647', '#191919', '#666666', '#d8d8d8'
src, stats_p, out = sys.argv[1:4]
rows = list(csv.DictReader(open(src)))
st = json.load(open(stats_p))
d = [r for r in rows if r['group'] == '승인 약물']
c = [r for r in rows if r['group'] == '최종 후보']

plt.rcParams.update({'axes.edgecolor': GRID, 'axes.labelcolor': INK2,
                     'xtick.color': INK2, 'ytick.color': INK2, 'text.color': INK})
fig, (a1, a2) = plt.subplots(1, 2, figsize=(13.5, 5.2))

lo, hi = 6.8, 9.8
a1.plot([lo, hi], [lo, hi], color=INK2, lw=1.3, ls='--')
a1.text(9.55, 9.45, '선택성 없음\n(PARP1 = PARP2)', fontsize=9.5, color=INK2, ha='right', va='top')
a1.scatter([float(r['pred_parp1']) for r in c], [float(r['pred_parp2']) for r in c],
           s=90, color=C2, zorder=3, label='최종 후보 8개')
a1.scatter([float(r['pred_parp1']) for r in d], [float(r['pred_parp2']) for r in d],
           s=120, color=DRUG, marker='D', zorder=4, label='승인 약물 4종')
OFF = {'올라파립': (-14, 10, 'right'), '탈라조파립': (14, -16, 'left'),
       '니라파립': (0, 13, 'center'), '루카파립': (0, 13, 'center')}
for r in d:
    dx, dy, ha = OFF.get(r['ligand'], (0, 12, 'center'))
    a1.annotate(r['ligand'], (float(r['pred_parp1']), float(r['pred_parp2'])),
                textcoords='offset points', xytext=(dx, dy), ha=ha, fontsize=10, color=INK)
a1.set_xlim(lo, hi); a1.set_ylim(lo, hi)
a1.set_xlabel('예측 PARP1 활성 (pChEMBL)'); a1.set_ylabel('예측 PARP2 활성 (pChEMBL)')
a1.set_title('후보 8개는 PARP2 쪽으로 기울었다', fontsize=12.5, pad=12)
a1.legend(frameon=False, loc='upper left', fontsize=10)
a1.spines[['top', 'right']].set_visible(False)
a1.grid(color=GRID, lw=0.7); a1.set_axisbelow(True)

order = d + sorted(c, key=lambda r: float(r['selectivity']))
vals = [float(r['selectivity']) for r in order]
yy = np.arange(len(order))[::-1]
cols = [DRUG if r['group'] == '승인 약물' else C2 for r in order]
a2.axvspan(-0.3, 0.3, color=GRID, alpha=0.55, zorder=0)
a2.barh(yy, vals, height=0.6, color=cols, zorder=3)
a2.axvline(0, color=INK2, lw=1.2)
for y, v in zip(yy, vals):
    a2.text(v + (0.06 if v >= 0 else -0.06), y, f'{v:+.2f}', va='center',
            ha='left' if v >= 0 else 'right', fontsize=9.5, color=INK)
a2.set_yticks(yy); a2.set_yticklabels([r['ligand'] for r in order], fontsize=10)
a2.set_xlim(-2.0, 1.9)
a2.set_xlabel('선택성 지표 = 예측 PARP1 빼기 예측 PARP2  (양수일수록 PARP1 쪽)', labelpad=8)
a2.set_title('니라파립이 양성 대조군 검증을 깼다', fontsize=12.5, pad=12)
a2.text(0.5, -0.195, '니라파립의 실제 IC50은 PARP1 3.8 nM / PARP2 2.1 nM 으로 PARP1 선택적이지 않다 '
        '→ 이 지표는 후보 순위에 쓸 수 없다', transform=a2.transAxes, ha='center',
        fontsize=10, color=DRUG)
a2.spines[['top', 'right']].set_visible(False)
a2.grid(axis='x', color=GRID, lw=0.7); a2.set_axisbelow(True)

plt.tight_layout()
plt.savefig(out, dpi=160, bbox_inches='tight')
print('saved', out)
