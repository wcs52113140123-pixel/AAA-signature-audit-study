"""41b_analysis15_label_free_positive_control.py — power check for 41_analysis15: 8 GSE57691 donor arrays are row-permuted
(simulated probe-value misalignment), perturbed (Gaussian noise sd 0.05/0.1/0.2 on log2 scale + per-sample
monotone re-scaling) and mapped back onto the 10 GSE57691 donors with the same exhaustive pairwise-correlation search.
Env: python."""
import numpy as np, pandas as pd, itertools, json
O = (__import__("os").environ.get("AAA_AUDIT_ROOT", ".")+ '/processed/audit/phase2/'); rng = np.random.default_rng(7)
X2 = pd.read_csv(O + 'analysis15/GSE57691_expr_raw.csv.gz', index_col=0); p2 = pd.read_csv(O + 'analysis15/GSE57691_pheno.csv')
s2 = list(X2.columns); d2 = [s2.index(s) for s in p2[p2.group == 'Control']['sample']]
rk = lambda M: pd.DataFrame(M).rank(axis=0).values / M.shape[0]
R2 = np.corrcoef(rk(X2.values).T); iu = np.triu_indices(8, 1)
perms = np.array(list(itertools.permutations(range(10), 8)), dtype=np.int16); Bc = R2[np.ix_(d2, d2)]; Ball = Bc[perms[:, iu[0]], perms[:, iu[1]]]
out = []
for sd in [0.05, 0.1, 0.2, 0.4]:
    for rep in range(5):
        pick = list(rng.choice(10, 8, replace=False)); Y = X2.values[:, [d2[i] for i in pick]]
        Y = Y[rng.permutation(Y.shape[0])] + rng.normal(0, sd, Y.shape); Y = Y * rng.uniform(0.9, 1.1, Y.shape[1]) + rng.uniform(-0.5, 0.5, Y.shape[1])
        A = np.corrcoef(rk(Y).T)[iu]; sse = ((Ball - A) ** 2).sum(1); k = int(np.argmin(sse))
        out.append(dict(noise_sd=sd, rep=rep, rmse=float(np.sqrt(sse[k] / 28)), correct_map=bool(list(perms[k]) == pick)))
d = pd.DataFrame(out); d.to_csv(O + 'analysis15/analysis15_label_free_positive_control.csv', index=False)
print(d.groupby('noise_sd').agg(rmse_median=('rmse', 'median'), rmse_max=('rmse', 'max'), frac_correct=('correct_map', 'mean')).round(4))
