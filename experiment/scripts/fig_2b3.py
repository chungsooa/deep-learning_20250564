import json, sys, csv
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import koreanize_matplotlib  # noqa
C1,C2,C3='#257de0','#f47230','#00b894'; INK,INK2,GRID='#191919','#666666','#d8d8d8'; DRUG='#ec4647'
plt.rcParams.update({'font.size':9,'axes.labelsize':9,'axes.titlesize':10,'xtick.labelsize':8.5,
 'ytick.labelsize':8.5,'legend.fontsize':8.5,'figure.dpi':200,'savefig.dpi':200,'savefig.bbox':'tight',
 'axes.edgecolor':GRID,'axes.labelcolor':INK,'text.color':INK,'xtick.color':INK2,'ytick.color':INK2,
 'font.family':'NanumGothic','axes.unicode_minus':False})
def tidy(ax,g='y'):
    ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
    if g: ax.grid(axis=g,color=GRID,lw=0.6,alpha=0.7); ax.set_axisbelow(True)

exp = sys.argv[1]
cv = json.load(open(f'{exp}/02_qsar/cv_results.json'))['results']
cp = json.load(open('/tmp/exp2b/cv/chemprop_cv.json'))
sv = json.load(open('/tmp/exp2b/svm/svm_cv.json'))
cb = json.load(open('/tmp/exp2b/chemberta/chemberta_cv.json'))

names = ['SVM (RBF)\n+ ECFP4','LightGBM\n+ ECFP4','RandomForest\n+ 기술자','Tanimoto\nk-NN',
         'Chemprop\nD-MPNN','ChemBERTa-2']
auc = [sv['roc_auc'], cv['scaffold/lgbm_ecfp4']['roc_auc'], cv['scaffold/rf_desc']['roc_auc'],
       cv['scaffold/knn_tanimoto']['roc_auc'], cp['roc_auc'], cb['roc_auc']]
rmse = [sv['rmse'], cv['scaffold/lgbm_ecfp4']['rmse'], cv['scaffold/rf_desc']['rmse'],
        cv['scaffold/knn_tanimoto']['rmse'], cp['rmse'], cb['rmse']]
# 가벼운 모델(2a)인지 무거운 모델(2b)인지
heavy = [True, False, False, False, True, True]
fig, axes = plt.subplots(1,2, figsize=(9.2,3.2))
x = np.arange(len(names))
for ax,(vals,title,better) in zip(axes, [(auc,'ROC-AUC (높을수록 좋음)',max),(rmse,'RMSE (낮을수록 좋음)',min)]):
    cols = [C2 if h else C1 for h in heavy]
    ax.bar(x, vals, 0.6, color=cols, zorder=3)
    for xi,v in zip(x,vals):
        ax.text(xi, v, f'{v:.3f}', ha='center', va='bottom', fontsize=7.5, color=INK)
    ax.set_xticks(x, names); ax.set_title(title, loc='left')
    ax.set_ylim(0, max(vals)*1.18); tidy(ax)
h = [plt.Rectangle((0,0),1,1,color=C1), plt.Rectangle((0,0),1,1,color=C2)]
fig.legend(h, ['2a 가벼운 모델 (CPU)','2b 무거운 모델'], frameon=False, ncol=2,
           loc='upper right', bbox_to_anchor=(0.995,1.04))
fig.suptitle('scaffold split 5-fold 교차검증 — 모델 6종', x=0.055, ha='left', fontsize=10)
fig.tight_layout(rect=(0,0,1,0.90))
fig.savefig(f'{exp}/figures/fig08_model_comparison_all.png'); plt.close(fig)

# ADMET 기준 보정
d = list(csv.DictReader(open(f'{exp}/03_admet/admet_holdout_drugs.csv')))
props = [('DILI','DILI',0.5),('hERG','hERG',0.5),('AMES','AMES',0.5),('CYP3A4_Veith','CYP3A4',0.7)]
fig, ax = plt.subplots(figsize=(6.2,3.0))
w = 0.2
for k,(col_,label,thr) in enumerate(props):
    vals = [float(r[col_]) for r in d]
    xs = np.arange(len(d))*1.0 + (k-1.5)*w
    ax.bar(xs, vals, w, color=[C1,C2,C3,'#f2a600'][k], zorder=3, label=label)
ax.axhline(0.5, color=DRUG, lw=1.3, ls='--', zorder=4)
ax.text(len(d)-0.4, 0.52, '일반 약물유사성 기준 0.5', color=DRUG, fontsize=8, ha='right')
ax.set_xticks(np.arange(len(d)), [r['drug'] for r in d])
ax.set_ylabel('예측 확률 (높을수록 나쁨)')
ax.set_ylim(0,1.1)
ax.set_title('승인된 PARP 저해제 4종의 ADMET 예측값', loc='left')
ax.legend(frameon=False, ncol=4, loc='upper center', bbox_to_anchor=(0.5,-0.18))
tidy(ax)
fig.savefig(f'{exp}/figures/fig09_admet_calibration.png'); plt.close(fig)
print('fig08, fig09 생성')
