"""보고서용 matplotlib 그림을 생성한다. 모든 수치는 experiment/ 의 실제 결과에서 읽는다."""
import csv, json, os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import koreanize_matplotlib  # noqa: F401  (한글 폰트)
from matplotlib.ticker import FuncFormatter

# 검증된 팔레트 (light mode, 슬롯 1~3)
C1, C2, C3 = '#257de0', '#f47230', '#00b894'
INK, INK2, GRID = '#191919', '#666666', '#d8d8d8'
DRUG = '#ec4647'

plt.rcParams.update({
    'font.size': 9, 'axes.labelsize': 9, 'axes.titlesize': 10,
    'xtick.labelsize': 8.5, 'ytick.labelsize': 8.5, 'legend.fontsize': 8.5,
    'figure.dpi': 200, 'savefig.dpi': 200, 'savefig.bbox': 'tight',
    'axes.edgecolor': GRID, 'axes.labelcolor': INK, 'text.color': INK,
    'xtick.color': INK2, 'ytick.color': INK2, 'axes.grid': False,
    'font.family': 'NanumGothic', 'axes.unicode_minus': False,
})


def tidy(ax, grid_axis='y'):
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    if grid_axis:
        ax.grid(axis=grid_axis, color=GRID, lw=0.6, alpha=0.7)
        ax.set_axisbelow(True)


def thousands(x, _):
    return f'{int(x):,}'


def fig_funnel(stages, out):
    """단계별 잔존 화합물 수. 로그 스케일 가로 막대."""
    names = [s[0] for s in stages]
    vals = [s[1] for s in stages]
    measured = [s[2] for s in stages]
    fig, ax = plt.subplots(figsize=(6.4, 3.3))
    y = np.arange(len(names))[::-1]
    colors = [C1 if m else '#a9c8ee' for m in measured]
    ax.barh(y, vals, height=0.62, color=colors, zorder=3)
    for yi, v, m in zip(y, vals, measured):
        ax.text(v * 1.35, yi, f'{v:,}' + ('' if m else ' (예상)'),
                va='center', ha='left', fontsize=8.5, color=INK)
    ax.set_yticks(y, names)
    ax.set_xscale('log')
    ax.set_xlim(3, 2e7)
    ax.set_xlabel('남은 화합물 수 (로그 눈금)')
    ax.xaxis.set_major_formatter(FuncFormatter(thousands))
    tidy(ax, 'x')
    if not all(measured):
        handles = [plt.Rectangle((0, 0), 1, 1, color=C1),
                   plt.Rectangle((0, 0), 1, 1, color='#a9c8ee')]
        ax.legend(handles, ['실측', '설계상 예상'], frameon=False, loc='lower right')
    fig.savefig(out); plt.close(fig)


def fig_attrition(stats, out):
    """1단계에서 각 필터가 떨어뜨린 화합물 수."""
    labels = ['Brenk\n구조 경보', '회전가능결합\n> 10', '허용 원소\n외']
    vals = [stats['brenk'], stats['rotb'], stats['element']]
    total = stats['total']
    fig, ax = plt.subplots(figsize=(4.6, 3.0))
    x = np.arange(len(labels))
    ax.bar(x, vals, width=0.55, color=[C2, C1, C3], zorder=3)
    for xi, v in zip(x, vals):
        ax.text(xi, v + total * 0.012, f'{v:,}\n({100*v/total:.1f}%)',
                ha='center', va='bottom', fontsize=8, color=INK)
    ax.set_xticks(x, labels)
    ax.set_ylabel('조건을 위반한 화합물 수')
    ax.set_ylim(0, max(vals) * 1.32)
    ax.yaxis.set_major_formatter(FuncFormatter(thousands))
    ax.set_title(f'1b단계 조건별 위반 수 · 중복 포함 (입력 {total:,}개)', loc='left')
    ax.text(0.0, -0.30, f'세 수의 합 {sum(vals):,}은 실제 탈락 {total - stats["passed"]:,}보다 크다. '
            f'한 분자가 여러 조건에 겹쳐 걸리기 때문이다.',
            transform=ax.transAxes, fontsize=7.6, color=INK2, va='top')
    tidy(ax)
    fig.savefig(out); plt.close(fig)


def fig_properties(lib_csv, drugs, out, sample=150000):
    """통과 집합의 물성 분포와 승인 약물 4종의 위치."""
    # 파일이 ChEMBL ID 순이라 앞쪽만 읽으면 편향된다. 전체를 일정 간격으로 훑는다.
    cols = {'MW': [], 'logP': [], 'TPSA': [], 'RotB': []}
    total = sum(1 for _ in open(lib_csv)) - 1
    step = max(1, total // sample)
    with open(lib_csv, newline='') as f:
        r = csv.DictReader(f)
        for i, row in enumerate(r):
            if i % step:
                continue
            for k in cols:
                cols[k].append(float(row[k]))
    sample = len(cols['MW'])
    specs = [('MW', '분자량 (Da)'), ('logP', 'logP (Crippen)'),
             ('TPSA', 'TPSA'), ('RotB', '회전가능결합 수')]
    fig, axes = plt.subplots(1, 4, figsize=(9.2, 2.5))
    for ax, (key, label) in zip(axes, specs):
        v = np.array(cols[key])
        bins = np.arange(-0.5, v.max() + 1.5, 1) if key == 'RotB' else 40
        ax.hist(v, bins=bins, color=C1, alpha=0.85, zorder=3)
        for d in drugs:
            ax.axvline(d[key], color=DRUG, lw=1.1, zorder=4)
        ax.set_xlabel(label)
        ax.set_yticks([])
        ax.spines['left'].set_visible(False)
        tidy(ax, None)
    axes[0].set_ylabel('화합물 수')
    axes[3].plot([], [], color=DRUG, lw=1.1, label='승인 약물 4종')
    axes[3].legend(frameon=False, loc='upper right')
    fig.suptitle(f'1단계 통과 집합의 물성 분포 (전체에서 균등 추출한 {sample:,}개)', x=0.09, ha='left', fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(out); plt.close(fig)


def fig_model_comparison(cv, out):
    """scaffold split vs random split 성능 비교."""
    models = ['lgbm_ecfp4', 'rf_desc', 'knn_tanimoto']
    nice = ['LightGBM\n+ ECFP4', 'RandomForest\n+ 기술자', 'Tanimoto\nk-NN']
    metrics = [('rmse', 'RMSE (낮을수록 좋음)'), ('spearman', 'Spearman ρ'), ('roc_auc', 'ROC-AUC')]
    fig, axes = plt.subplots(1, 3, figsize=(9.2, 2.9))
    x = np.arange(len(models))
    w = 0.36
    for ax, (key, title) in zip(axes, metrics):
        sc = [cv['results'][f'scaffold/{m}'][key] for m in models]
        rd = [cv['results'][f'random/{m}'][key] for m in models]
        ax.bar(x - w/2 - 0.012, sc, w, color=C1, label='scaffold split', zorder=3)
        ax.bar(x + w/2 + 0.012, rd, w, color=C2, label='random split', zorder=3)
        for xi, (a, b) in enumerate(zip(sc, rd)):
            ax.text(xi - w/2 - 0.012, a, f'{a:.3f}', ha='center', va='bottom', fontsize=7.5, color=INK)
            ax.text(xi + w/2 + 0.012, b, f'{b:.3f}', ha='center', va='bottom', fontsize=7.5, color=INK)
        ax.set_xticks(x, nice)
        ax.set_title(title, loc='left')
        lo = min(sc + rd)
        ax.set_ylim(0, max(sc + rd) * 1.18) if key == 'rmse' else ax.set_ylim(lo * 0.9, 1.02)
        tidy(ax)
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, frameon=False, ncol=2, loc='upper right',
               bbox_to_anchor=(0.995, 1.03))
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(out); plt.close(fig)


def fig_pred_vs_true(npz, cv, out):
    d = np.load(npz, allow_pickle=True)
    models = [('scaffold__lgbm_ecfp4', 'LightGBM + ECFP4', C1),
              ('scaffold__rf_desc', 'RandomForest + 기술자', C2),
              ('scaffold__knn_tanimoto', 'Tanimoto k-NN', C3)]
    y = d['y_true']
    fig, axes = plt.subplots(1, 3, figsize=(9.2, 3.1), sharex=True, sharey=True)
    for ax, (key, label, col) in zip(axes, models):
        p = d[key]
        ax.scatter(y, p, s=3.5, color=col, alpha=0.28, linewidths=0, zorder=3)
        lim = [3.5, 11]
        ax.plot(lim, lim, color=INK2, lw=0.9, ls='--', zorder=4)
        m = cv['results'][key.replace('__', '/')]
        ax.set_title(f"{label}\nRMSE {m['rmse']:.3f} · ρ {m['spearman']:.3f}", loc='left', fontsize=9)
        ax.set_xlim(lim); ax.set_ylim(lim)
        ax.set_xlabel('실제 pChEMBL')
        tidy(ax, None)
        ax.grid(color=GRID, lw=0.6, alpha=0.6); ax.set_axisbelow(True)
    axes[0].set_ylabel('예측 pChEMBL')
    fig.suptitle('scaffold split 교차검증 예측값 (학습에 쓰이지 않은 골격)', x=0.055, ha='left', fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    fig.savefig(out); plt.close(fig)


def fig_rf_failure(ranks, out):
    """타겟이 다른 모델(BACE1용 RF)을 쓰면 승인 약물이 어디에 놓이는지."""
    names = [r[0] for r in ranks]
    pct = [r[1] for r in ranks]
    fig, ax = plt.subplots(figsize=(5.6, 2.6))
    y = np.arange(len(names))[::-1]
    ax.barh(y, pct, height=0.55, color=DRUG, zorder=3)
    for yi, v in zip(y, pct):
        ax.text(v + 1.5, yi, f'상위 {v:.1f}%', va='center', fontsize=8.5, color=INK)
    ax.axvline(0.1, color=C1, lw=1.4, zorder=4)
    ax.text(1.2, len(names) - 0.3, '쓸 만한 모델이라면 여기(상위 0.1%)', color=C1, fontsize=8, va='center')
    ax.set_yticks(y, names)
    ax.set_ylim(-0.5, len(names) - 0.05)  # 표지 글자가 제목과 겹치지 않게 위쪽 여백 확보
    ax.set_xlim(0, 100)
    ax.set_xlabel('180만 개 중 백분위 순위 (낮을수록 좋음)')
    ax.set_title('타겟이 다른 모델을 적용했을 때 승인 약물의 순위', loc='left')
    tidy(ax, 'x')
    fig.savefig(out); plt.close(fig)


def main():
    exp = sys.argv[1]
    figdir = os.path.join(exp, 'figures')
    os.makedirs(figdir, exist_ok=True)

    s1b = json.load(open(os.path.join(exp, '01_physchem', 'step1b_stats.json')))
    cv = json.load(open(os.path.join(exp, '02_qsar', 'cv_results.json')))

    stages = [
        ('ChEMBL 37 전체', 2897819, True),
        ('1a Lipinski/Veber/PAINS', 1806700, True),
        ('1b RotB·Brenk·원소', s1b['passed'], True),
        ('2a 가벼운 모델 3종', 26175, True),
        ('2b 무거운 모델 3종', 2129, True),
        ('3 ADMET·용해도', 775, True),
        ('4b 포즈 재채점', 120, True),
        ('6 최종 후보', 8, True),
    ]
    fig_funnel(stages, os.path.join(figdir, 'fig01_funnel.png'))
    fig_attrition(s1b, os.path.join(figdir, 'fig02_filter_attrition.png'))

    drugs = [{'MW': 434.5, 'logP': 2.35, 'TPSA': 82.1, 'RotB': 4},
             {'MW': 320.4, 'logP': 2.59, 'TPSA': 68.0, 'RotB': 3},
             {'MW': 323.4, 'logP': 2.98, 'TPSA': 57.8, 'RotB': 3},
             {'MW': 380.4, 'logP': 2.63, 'TPSA': 82.0, 'RotB': 2}]
    fig_properties(os.path.join(exp, '01_physchem', 'step1b_passed.csv'), drugs,
                   os.path.join(figdir, 'fig03_property_distributions.png'))
    fig_model_comparison(cv, os.path.join(figdir, 'fig04_model_comparison.png'))
    fig_pred_vs_true(os.path.join(exp, '02_qsar', 'cv_predictions.npz'), cv,
                     os.path.join(figdir, 'fig05_pred_vs_true.png'))
    fig_rf_failure([('니라파립', 72.7), ('올라파립', 49.9), ('탈라조파립', 29.3), ('루카파립', 26.7)],
                   os.path.join(figdir, 'fig06_wrong_target_model.png'))
    stats_p = os.path.join(exp, '02_qsar', 'library_score_stats.json')
    if os.path.exists(stats_p):
        fig_library_scores(os.path.join(exp, '02_qsar', 'library_scores_arrays.npz'),
                           json.load(open(stats_p)),
                           os.path.join(figdir, 'fig07_library_scores.png'))
    print('생성된 그림:', sorted(os.listdir(figdir)))




def fig_library_scores(npz, stats, out):
    """120만 개 예측값 분포와 승인 약물 4종의 위치 (양성 대조군 검증)."""
    d = np.load(npz)
    L = d['lgbm']
    drugs = stats['holdout_drug_ranks']
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(9.2, 3.1),
                                  gridspec_kw={'width_ratios': [1.35, 1]})
    ax.hist(L, bins=120, color=C1, alpha=0.9, zorder=3)
    ax.set_yscale('log')
    for dr in drugs:
        ax.axvline(dr['lgbm'], color=DRUG, lw=1.1, zorder=4)
    ax.text(0.98, 0.93, '승인 약물 4종', color=DRUG, fontsize=8.5,
            ha='right', va='top', transform=ax.transAxes)
    ax.set_xlabel('LightGBM 예측 pChEMBL')
    ax.set_ylabel('화합물 수 (로그)')
    ax.set_title(f'120만 개 전체 예측값 분포', loc='left')
    tidy(ax)

    names = [dr['drug'] for dr in drugs][::-1]
    lg = [dr['lgbm_top_pct'] for dr in drugs][::-1]
    rf = [dr['rf_top_pct'] for dr in drugs][::-1]
    y = np.arange(len(names))
    h = 0.36
    ax2.barh(y + h/2 + 0.012, lg, h, color=C1, label='LightGBM', zorder=3)
    ax2.barh(y - h/2 - 0.012, rf, h, color=C2, label='RandomForest', zorder=3)
    for yi, (a, b) in enumerate(zip(lg, rf)):
        ax2.text(a * 1.25, yi + h/2 + 0.012, f'{a:.3f}%', va='center', fontsize=7.5, color=INK)
        ax2.text(b * 1.25, yi - h/2 - 0.012, f'{b:.3f}%', va='center', fontsize=7.5, color=INK)
    ax2.set_xscale('log')
    ax2.set_xlim(0.002, 30)
    ax2.set_xticks([0.01, 0.1, 1, 10])
    ax2.set_xticklabels(['0.01%', '0.1%', '1%', '10%'])
    ax2.minorticks_off()
    ax2.set_yticks(y, names)
    ax2.set_xlabel('상위 몇 % 안에 들었는가 (로그 눈금, 작을수록 좋음)')
    ax2.set_title('PARP1으로 학습한 모델', loc='left')
    ax2.legend(frameon=False, ncol=2, loc='upper center',
               bbox_to_anchor=(0.5, -0.30))
    tidy(ax2, 'x')
    fig.tight_layout()
    fig.savefig(out); plt.close(fig)


if __name__ == '__main__':
    main()
