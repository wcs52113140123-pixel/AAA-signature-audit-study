"""fig5_regen_label_free_nulls.py — exact seeded replay of scripts/phase2/41c that additionally stores the per-draw null and
positive-control r values for Fig. 5. Writes ONLY to processed/figure_inputs/fig5_data/. Env: python."""
"""41c_analysis15_label_free_corr_criterion.py — variant of 41/41b using a scale-invariant criterion: the injective map
maximising the Pearson correlation between the 28 pairwise sample correlations of the source series and those of the
target series (robust to uniform attenuation from re-normalisation/noise). Observed (GSE47472 donors -> GSE57691
donors), nulls (GSE47472 AAA-neck 8-subsets -> GSE57691 donors; GSE47472 donors -> random 10-subsets of GSE57691 AAA),
and positive control (8 GSE57691 donor arrays row-permuted + noise sd 0.05-0.4 + rescaling -> GSE57691 donors). Env: python."""
import numpy as np, pandas as pd, itertools, json
O = (__import__("os").environ.get("AAA_AUDIT_ROOT", ".")+ '/processed/audit/phase2/'); rng = np.random.default_rng(20261207)
X1 = pd.read_csv(O + 'analysis15/GSE47472_expr_raw.csv.gz', index_col=0); X2 = pd.read_csv(O + 'analysis15/GSE57691_expr_raw.csv.gz', index_col=0)
p1 = pd.read_csv(O + 'analysis15/GSE47472_pheno.csv'); p2 = pd.read_csv(O + 'analysis15/GSE57691_pheno.csv')
rk = lambda M: pd.DataFrame(M).rank(axis=0).values / M.shape[0]
R1 = np.corrcoef(rk(X1.values).T); R2 = np.corrcoef(rk(X2.values).T); s1 = list(X1.columns); s2 = list(X2.columns)
d1 = [s1.index(s) for s in p1[p1.group == 'Control']['sample']]; n1 = [s1.index(s) for s in p1[p1.group == 'AAA_neck']['sample']]
d2 = [s2.index(s) for s in p2[p2.group == 'Control']['sample']]; a2 = [s2.index(s) for s in p2[p2.group == 'AAA']['sample']]
iu = np.triu_indices(8, 1); perms = np.array(list(itertools.permutations(range(10), 8)), dtype=np.int16)
def best(A, Rt, cand):
    B = Rt[np.ix_(cand, cand)][perms[:, iu[0]], perms[:, iu[1]]]
    Bz = (B - B.mean(1, keepdims=True)) / B.std(1, keepdims=True); Az = (A - A.mean()) / A.std(); r = Bz @ Az / len(A); k = int(np.argmax(r)); return float(r[k]), list(perms[k])
obs = best(R1[np.ix_(d1, d1)][iu], R2, d2)
nn = [best(R1[np.ix_(s, s)][iu], R2, d2)[0] for s in [list(rng.choice(n1, 8, replace=False)) for _ in range(100)]]
na = [best(R1[np.ix_(d1, d1)][iu], R2, list(rng.choice(a2, 10, replace=False)))[0] for _ in range(100)]
pc = []
for sd in [0.05, 0.1, 0.2, 0.4]:
    for rep in range(5):
        pick = list(rng.choice(10, 8, replace=False)); Y = X2.values[:, [d2[i] for i in pick]]
        Y = Y[rng.permutation(Y.shape[0])] + rng.normal(0, sd, Y.shape); Y = Y * rng.uniform(0.9, 1.1, Y.shape[1]) + rng.uniform(-0.5, 0.5, Y.shape[1])
        r, mp = best(np.corrcoef(rk(Y).T)[iu], R2, d2); pc.append(dict(noise_sd=sd, rep=rep, best_r=r, correct_map=bool(mp == pick)))
pc = pd.DataFrame(pc)
res = dict(observed_best_r=obs[0], observed_map={s1[d1[i]]: s2[d2[j]] for i, j in enumerate(obs[1])}, null_neck_to_donors_r_median=float(np.median(nn)), null_neck_to_donors_r_max=float(np.max(nn)),
           null_donors_to_randomAAA_r_median=float(np.median(na)), null_donors_to_randomAAA_r_max=float(np.max(na)), p_obs_vs_null_randomAAA=float((1 + np.sum(np.array(na) >= obs[0])) / (len(na) + 1)),
           p_obs_vs_null_neck=float((1 + np.sum(np.array(nn) >= obs[0])) / (len(nn) + 1)),
           positive_control=pc.groupby('noise_sd').agg(best_r_median=('best_r', 'median'), frac_correct=('correct_map', 'mean')).reset_index().to_dict('records'))
O2 = (__import__("os").environ.get("AAA_AUDIT_ROOT", ".")+ '/processed/figure_inputs/fig5_data/')
json.dump(res, open(O2 + 'label_free_replay_summary.json', 'w'), indent=1, default=float)
pd.concat([pd.DataFrame({'set': 'null_neck_subsets_to_donors', 'best_r': nn}), pd.DataFrame({'set': 'null_donors_to_random_AAA', 'best_r': na}),
           pc.rename(columns={'noise_sd': 'noise_sd'}).assign(set='positive_control')]).to_csv(O2 + 'label_free_draws.csv', index=False)
