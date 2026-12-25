"""39d_analysis07_evaluate.py — Secondary analysis. accuracy of NNLS / BayesPrism on pseudo-bulk mixtures of known composition.
Truth: cell fraction and UMI (mRNA) fraction. Metrics per method x reference x scale (pooled over the 4 held-out
datasets and per dataset): Pearson, Spearman, bias (mean est - truth), RMSE for SMC, immune (8 types), T, B, NK,
Macrophage_Mono, Fibroblast; AUC of low estimated SMC for AAA-like vs control-like mixtures vs the AUC of the truth;
T/B/NK confusion: regression of each estimated fraction on all 12 true UMI fractions (spill-over coefficients) and
cross-correlations. Env: python."""
import pandas as pd, numpy as np, os
from scipy.stats import pearsonr, spearmanr, mannwhitneyu
MX = (__import__("os").environ.get("AAA_AUDIT_ROOT", ".")+ '/processed/audit/phase2/analysis07_mixtures/'); O = (__import__("os").environ.get("AAA_AUDIT_ROOT", ".")+ '/processed/audit/phase2/')
TYPES = ["B","DC","Endothelial","Fibroblast","Macrophage_Mono","Mast","NK","Neutrophil","Pericyte","Plasma","SMC","T"]
IMM = ['Macrophage_Mono', 'T', 'B', 'Plasma', 'NK', 'DC', 'Neutrophil', 'Mast']
tr = pd.read_csv(MX + 'mixtures_truth.csv')
STR = ['SMC', 'Pericyte', 'Fibroblast', 'Endothelial']
for p in ['cell', 'umi']:
    tr[f'{p}_immune'] = tr[[f'{p}_{t}' for t in IMM]].sum(1); tr[f'{p}_contractile'] = tr[f'{p}_SMC'] + tr[f'{p}_Pericyte']; tr[f'{p}_stromal'] = tr[[f'{p}_{t}' for t in STR]].sum(1)
est = [pd.read_csv(MX + 'analysis07_nnls_estimates.csv')]
if os.path.exists(MX + 'analysis07_bayesprism_estimates.csv'): est.append(pd.read_csv(MX + 'analysis07_bayesprism_estimates.csv'))
E = pd.concat(est, ignore_index=True); E['immune'] = E[IMM].sum(1); E['contractile'] = E.SMC + E.Pericyte; E['stromal'] = E[STR].sum(1)
E = E.merge(tr, on='mixture'); y = (E.profile == 'AAA_like').astype(int)
def auc(score, yy): s = np.asarray(score); yy = np.asarray(yy); return mannwhitneyu(s[yy == 1], s[yy == 0]).statistic / (yy.sum() * (len(yy) - yy.sum()))
rows, aucs, conf = [], [], []
for (m, r, sc), d in E.groupby(['method', 'reference', 'scale']):
    for split, dd in [('pooled', d)] + [(h, g) for h, g in d.groupby('heldout_dataset')]:
        for t in ['SMC', 'contractile', 'stromal', 'immune', 'Pericyte', 'T', 'B', 'NK', 'Macrophage_Mono', 'Fibroblast', 'Endothelial', 'Plasma']:
            for tt in ['cell', 'umi']:
                e = dd[t].values; g = dd[f'{tt}_{t}'].values
                rows.append(dict(method=m, reference=r, scale=sc, split=split, celltype=t, truth=tt, n=len(dd), pearson=pearsonr(e, g)[0], spearman=spearmanr(e, g)[0],
                                 bias=np.mean(e - g), rmse=np.sqrt(np.mean((e - g) ** 2)), mean_est=e.mean(), mean_truth=g.mean()))
        yy = (dd.profile == 'AAA_like').astype(int).values
        aucs.append(dict(method=m, reference=r, scale=sc, split=split, n=len(dd), auc_lowSMC_est=auc(-dd.SMC, yy), auc_lowSMC_true_cell=auc(-dd.cell_SMC, yy),
                         auc_lowSMC_true_umi=auc(-dd.umi_SMC, yy), auc_highImmune_est=auc(dd.immune, yy), auc_highImmune_true_cell=auc(dd.cell_immune, yy),
                         auc_highImmune_true_umi=auc(dd.umi_immune, yy), auc_lowContractile_est=auc(-dd.contractile, yy), auc_lowStromal_est=auc(-dd.stromal, yy),
                         auc_lowContractile_true_umi=auc(-dd.umi_contractile, yy), auc_lowStromal_true_umi=auc(-dd.umi_stromal, yy)))
    # confusion (pooled): est_k = sum_j beta_kj * true_umi_j (no intercept)
    Tm = d[[f'umi_{t}' for t in TYPES]].values
    for k in ['T', 'B', 'NK', 'Plasma', 'Macrophage_Mono', 'SMC']:
        beta = np.linalg.lstsq(Tm, d[k].values, rcond=None)[0]
        conf.append(dict(method=m, reference=r, scale=sc, estimated=k, **{f'beta_true_{t}': b for t, b in zip(TYPES, beta)},
                         **{f'cor_with_true_{t}': pearsonr(d[k], d[f'umi_{t}'])[0] for t in ['T', 'B', 'NK', 'Plasma']}))
A = pd.DataFrame(rows); Au = pd.DataFrame(aucs); Cf = pd.DataFrame(conf)
A.to_csv(O + 'analysis07_deconv_accuracy.csv', index=False); Au.to_csv(O + 'analysis07_deconv_auc_preservation.csv', index=False); Cf.to_csv(O + 'analysis07_tcell_confusion.csv', index=False)
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)
k = A[(A.split == 'pooled') & (A.truth == 'umi') & A.celltype.isin(['SMC', 'contractile', 'stromal', 'immune', 'T', 'B', 'NK'])]
print(k.pivot_table(index=['method', 'reference', 'scale'], columns='celltype', values=['pearson', 'bias', 'rmse']).round(3).to_string())
k2 = A[(A.split == 'pooled') & (A.truth == 'cell') & A.celltype.isin(['SMC', 'immune'])]
print(k2.pivot_table(index=['method', 'reference', 'scale'], columns='celltype', values=['pearson', 'bias', 'rmse']).round(3).to_string())
print(Au[Au.split == 'pooled'].round(3).to_string(index=False))
print(Au[Au.split != 'pooled'][['method', 'reference', 'scale', 'split', 'auc_lowSMC_est', 'auc_lowSMC_true_cell', 'auc_lowContractile_est', 'auc_lowStromal_est', 'auc_highImmune_est']].round(3).to_string(index=False))
print(Cf[Cf.estimated.isin(['T', 'B', 'NK'])][['method', 'reference', 'scale', 'estimated', 'beta_true_T', 'beta_true_B', 'beta_true_NK', 'beta_true_Plasma', 'cor_with_true_T', 'cor_with_true_B', 'cor_with_true_NK']].round(3).to_string(index=False))
