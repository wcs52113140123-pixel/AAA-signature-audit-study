"""44_threshold_overlap_sensitivity.py
Sensitivity of the corpus-level replication count to (i) the null percentile used as threshold and
(ii) genes shared between published signatures. Post hoc analysis, added December 2026.
Input : Supplementary Tables workbook (sheets S1_signature_genes, S2_combined_p_B1000, S2_combined_p_B20000)
Output: S13_threshold_sweep.csv, S13_overlap_null.csv, S13_disjoint_subsets.csv
Usage : python 44_threshold_overlap_sensitivity.py <workbook.xlsx> <output_dir>
Needs : numpy, pandas, openpyxl
"""
import sys
from statistics import NormalDist
import numpy as np
import pandas as pd

wb, outdir = sys.argv[1], sys.argv[2]
from pathlib import Path
Path(outdir).mkdir(exist_ok=True,parents=True)
from pathlib import Path
Path(outdir).mkdir(exist_ok=True,parents=True)
rng = np.random.default_rng(20261223)
COHORTS = ["GSE57691", "GSE232911"]          # the two informative cohorts


def pb_tail(ps, obs):
    """P(count >= obs) for independent Bernoulli trials with probabilities ps."""
    d = np.array([1.0])
    for p in ps:
        d = np.convolve(d, [1 - p, p])
    return float(d[int(obs):].sum())


def read_p(sheet):
    t = pd.read_excel(wb, sheet_name=sheet)
    return t, {r.sig_id: dict(zip(str(r.cohorts).split(";"), map(float, str(r.p_emp).split(";"))))
               for r in t.itertuples()}


def lenient(p, a):
    """AUC above the (1 - a) null quantile in at least half of the informative cohorts."""
    return sum(x <= a + 1e-12 for x in p.values()) >= len(p) / 2


t1, P1 = read_p("S2_combined_p_B1000")
t20, P20 = read_p("S2_combined_p_B20000")
ids = t20.sig_id.tolist()
n = len(ids)

# (i) threshold sweep -------------------------------------------------------------------------
rows = []
for label, P in (("20000", P20), ("1000", P1)):
    for q in (0.80, 0.85, 0.90, 0.925, 0.95, 0.96, 0.97, 0.975, 0.98, 0.99):
        a = 1 - q
        obs = sum(lenient(p, a) for p in P.values())
        ps = [a if len(p) == 1 else 1 - (1 - a) ** 2 for p in P.values()]
        rows.append((label, q, obs, sum(ps), pb_tail(ps, obs)))
sweep = pd.DataFrame(rows, columns=["null_sets_B", "null_percentile", "observed", "expected", "P_one_sided"])

# (ii) gene overlap ---------------------------------------------------------------------------
g = pd.read_excel(wb, sheet_name="S1_signature_genes")
g = g[g.stage == "final"]
g["sym"] = g.hgnc_symbol.fillna(g.gene_as_written).astype(str).str.upper()
sets = g.groupby("pmid").sym.apply(set)
G = [sets[i] for i in ids]
size = np.array([len(x) for x in G], float)
shared = np.array([[len(x & y) for y in G] for x in G])
R = shared / np.sqrt(np.outer(size, size))   # 1 on the diagonal
adj = (shared > 0) & ~np.eye(n, dtype=bool)
mask = np.array([[c in P1[i] for c in COHORTS] for i in ids])


def factor(M):
    w, v = np.linalg.eigh(M)
    M = v * np.clip(w, 1e-9, None) @ v.T
    s = np.sqrt(np.diag(M))
    return np.linalg.cholesky(M / np.outer(s, s) + 1e-9 * np.eye(n))


rows, N = [], 20000
for label, M in (("independent", np.eye(n)), ("shared genes / geometric mean size", R),
                 ("square root of the above", np.sqrt(np.clip(R, 0, 1)))):
    L = factor(M)
    for q in (0.90, 0.95, 0.975, 0.98):
        z = NormalDist().inv_cdf(q)
        hit = sum((((rng.standard_normal((N, n)) @ L.T) > z) & mask[:, j]).astype(int) for j in range(2))
        c = (hit >= mask.sum(1) / 2).sum(1)
        obs = sum(lenient(P1[i], 1 - q) for i in ids)
        rows.append((label, q, obs, c.mean(), *np.quantile(c, [0.025, 0.975]), (1 + (c >= obs).sum()) / (N + 1)))
null = pd.DataFrame(rows, columns=["signature_correlation", "null_percentile", "observed", "null_mean",
                                   "null_q025", "null_q975", "P_one_sided"])

rep = np.array([lenient(P1[i], 0.05) for i in ids])
prob = np.where(mask.sum(1) == 1, 0.05, 1 - 0.95 ** 2)
rows = []
for b in range(5000):
    left, keep = np.ones(n, bool), []
    for i in rng.permutation(n):
        if left[i]:
            keep.append(i)
            left[adj[i]] = False
    rows.append((b + 1, len(keep), int(rep[keep].sum()), prob[keep].sum(), pb_tail(prob[keep], rep[keep].sum())))
sub = pd.DataFrame(rows, columns=["subset", "n_signatures", "observed", "expected", "P_one_sided"])

sweep.to_csv(f"{outdir}/S13_threshold_sweep.csv", index=False)
null.to_csv(f"{outdir}/S13_overlap_null.csv", index=False)
sub.to_csv(f"{outdir}/S13_disjoint_subsets.csv", index=False)
print(sweep.round(5).to_string()); print(null.round(4).to_string())
print("pairs sharing a gene", int(adj.sum() / 2), "of", n * (n - 1) // 2)
print(sub.describe().round(4).to_string())
