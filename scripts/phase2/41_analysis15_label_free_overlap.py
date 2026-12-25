"""41_analysis15_label_free_overlap.py — Secondary analysis. are the GSE47472 organ-donor controls the same arrays/donors
as GSE57691 controls? The GSE47472 matrix is probe-value misaligned, so gene-label-based correlation is blind (r ~ 0.05).
Label-free tests:
 (1) within-series sample-sample correlation matrices are invariant to any row permutation; find the injective map
     sigma: 8 GSE47472 donors -> GSE57691 samples minimising sum of squared differences of the 28 pairwise r
     (exhaustive over the 10 GSE57691 donors, 10P8 = 1,814,400 maps); null: the same search for 8-subsets of
     GSE47472 AAA-neck samples (200 random subsets) and for GSE47472 donors mapped onto random 10-subsets of GSE57691 AAA.
 (2) row recovery: with the best sigma, each GSE47472 donor-row (8 values) is matched to its most correlated GSE57691
     row across the matched donors; near-identical rows (r > 0.99 and |mean diff| small) for most genes would indicate
     the same hybridisations; null: same with sigma shuffled.
Env: python. Seed 20261207."""
import numpy as np, pandas as pd, itertools, json
O = (__import__("os").environ.get("AAA_AUDIT_ROOT", ".")+ '/processed/audit/phase2/'); rng = np.random.default_rng(20261207)
X1 = pd.read_csv(O + 'analysis15/GSE47472_expr_raw.csv.gz', index_col=0); X2 = pd.read_csv(O + 'analysis15/GSE57691_expr_raw.csv.gz', index_col=0)
p1 = pd.read_csv(O + 'analysis15/GSE47472_pheno.csv'); p2 = pd.read_csv(O + 'analysis15/GSE57691_pheno.csv')
def rk(X): return X.rank(axis=0) / len(X)
R1 = np.corrcoef(rk(X1).T.values); R2 = np.corrcoef(rk(X2).T.values)
s1 = list(X1.columns); s2 = list(X2.columns)
d1 = [s1.index(s) for s in p1[p1.group == 'Control']['sample']]; n1 = [s1.index(s) for s in p1[p1.group == 'AAA_neck']['sample']]
d2 = [s2.index(s) for s in p2[p2.group == 'Control']['sample']]; a2 = [s2.index(s) for s in p2[p2.group == 'AAA']['sample']]
iu = np.triu_indices(8, 1)
def best_map(src, cand):
    A = R1[np.ix_(src, src)][iu]                                  # 28 target correlations
    perms = np.array(list(itertools.permutations(range(len(cand)), 8)), dtype=np.int16)
    Bc = R2[np.ix_(cand, cand)]
    B = Bc[perms[:, iu[0]], perms[:, iu[1]]]                       # (n_perm, 28)
    sse = ((B - A) ** 2).sum(1); k = np.argmin(sse)
    return sse[k], [cand[j] for j in perms[k]], np.sqrt(sse[k] / 28), float(np.corrcoef(A, B[k])[0, 1])
obs = best_map(d1, d2)
print('donors->donors: rmse', round(obs[2], 5), 'r(pairwise r)', round(obs[3], 4), 'map', [s2[j] for j in obs[1]])
null_neck = [best_map(list(rng.choice(n1, 8, replace=False)), d2)[2] for _ in range(100)]
null_aaa = [best_map(d1, list(rng.choice(a2, 10, replace=False)))[2] for _ in range(100)]
print('null neck->donors rmse: min', round(min(null_neck), 5), 'median', round(float(np.median(null_neck)), 5))
print('null donors->random AAA: min', round(min(null_aaa), 5), 'median', round(float(np.median(null_aaa)), 5))
# (2) row recovery using the best map
Y1 = X1.iloc[:, d1].values; Y2 = X2.iloc[:, obs[1]].values
def rowmatch(Y1, Y2):
    Z1 = (Y1 - Y1.mean(1, keepdims=True)) / (Y1.std(1, keepdims=True) + 1e-9); Z2 = (Y2 - Y2.mean(1, keepdims=True)) / (Y2.std(1, keepdims=True) + 1e-9)
    best = np.full(len(Z1), -1.0); arg = np.zeros(len(Z1), int)
    for i in range(0, len(Z2), 2000):
        C = Z1 @ Z2[i:i + 2000].T / Z1.shape[1]; j = C.argmax(1); v = C[np.arange(len(Z1)), j]; upd = v > best; best[upd] = v[upd]; arg[upd] = j[upd] + i
    md = np.abs(Y1.mean(1) - Y2[arg].mean(1)); return best, arg, md
b, arg, md = rowmatch(Y1, Y2)
perm_sig = list(rng.permutation(obs[1])); bn, argn, mdn = rowmatch(Y1, X2.iloc[:, perm_sig].values)
res = dict(rmse_best_map=obs[2], r_pairwise_best_map=obs[3], best_map={s1[a]: s2[b_] for a, b_ in zip(d1, obs[1])},
           null_neck_rmse_min=min(null_neck), null_neck_rmse_median=float(np.median(null_neck)), null_aaa_rmse_min=min(null_aaa), null_aaa_rmse_median=float(np.median(null_aaa)),
           rows=len(b), rowmatch_frac_r_gt_0_99=float((b > 0.99).mean()), rowmatch_frac_r_gt_0_99_and_meandiff_lt_0_1=float(((b > 0.99) & (md < 0.1)).mean()),
           rowmatch_median_r=float(np.median(b)), null_rowmatch_frac_r_gt_0_99=float((bn > 0.99).mean()), null_rowmatch_median_r=float(np.median(bn)),
           rowmatch_unique_targets=int(len(np.unique(arg))), same_label_fraction=float(np.mean(X1.index.values == X2.index.values[arg])))
print(json.dumps({k: (round(v, 5) if isinstance(v, float) else v) for k, v in res.items()}, indent=1))
json.dump(res, open(O + 'analysis15_label_free_donor_overlap.json', 'w'), indent=1)
pd.DataFrame({'null': ['neck_subset_to_donors'] * len(null_neck) + ['donors_to_random_AAA'] * len(null_aaa), 'rmse': null_neck + null_aaa}).to_csv(O + 'analysis15/analysis15_label_free_null_rmse.csv', index=False)
pd.DataFrame({'gse47472_row_label': X1.index, 'best_gse57691_row_label': X2.index.values[arg], 'r': b, 'abs_mean_diff': md}).to_csv(O + 'analysis15/analysis15_rowmatch_gse47472_to_gse57691.csv.gz', index=False)
