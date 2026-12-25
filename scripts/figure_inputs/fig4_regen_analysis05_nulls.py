"""fig4_regen_analysis05_nulls.py — exact seeded re-run of scripts/phase2/33_analysis05_compartment_locus_aware.py that additionally
stores the null vectors (gene-level expression-matched and locus-permutation) for figure distributions. Writes ONLY to
processed/figure_inputs/fig4_nulls/ (never overwrites phase2 tables). Env: aaa-sc."""
"""33_analysis05_compartment_locus_aware.py — Secondary analysis. compartment divergence of genetic vs signature genes with
(i) symbol-harmonised genetic table (31_symbol_harmonisation_genetics.R), (ii) expression-matched gene null
(atlas mean-CPM decile; sensitivity: max / median CPM), (iii) locus-aware tests (single-linkage 1-Mb clusters on
GRCh37 gene bodies; locus statistic = mean within-locus stromal fraction; null = whole contiguous blocks of k genes
matched on mean expression decile; and one-gene-per-locus matched null), (iv) per-reference (integrated + 4
single-dataset references rebuilt from atlas_publication.h5ad as pseudobulk CPM), (v) with/without the stated CPM>=1 filter,
(vi) excluding whole loci containing systemic lipid/nicotinic genes. Env: aaa-sc. Seed 20261207."""
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp, pickle, os
from scipy.stats import fisher_exact
B = (__import__("os").environ.get("AAA_AUDIT_ROOT", ".")+ '/'); OUT = B + 'processed/genetics/phase2/'; OUT2 = B + 'processed/figure_inputs/fig4_nulls/'
rng = np.random.default_rng(20261207); N = 5000
STROMAL = ['SMC', 'Fibroblast', 'Pericyte', 'Endothelial']
SYS_REQ = ['APOA5','APOC3','LPA','CETP','SCARB1','LDLR','PCSK9','CHRNA3','CHRNA5','PSMA4','IREB2','HYKK']
ref = pd.read_csv(B + 'processed/scrna/celltype_reference.csv', index_col=0); types = list(ref.columns)
pk = OUT + 'references_by_dataset.pkl'
if os.path.exists(pk):
    refs = pickle.load(open(pk, 'rb'))['refs']
else:
    A = ad.read_h5ad(B + 'processed/scrna/atlas_publication.h5ad'); C = A.layers['counts'].tocsr().astype(float); obs = A.obs
    refs = {'integrated_atlas': ref.copy()}
    for ds in ['GSE155468', 'GSE237230', 'GSE166676', 'GSE224587']:
        cols = {}
        for t in types:
            ix = np.where((obs.dataset.values == ds) & (obs.celltype.values == t))[0]
            s = np.asarray(C[ix].sum(0)).ravel() if len(ix) else np.full(C.shape[1], np.nan); cols[t] = s
        r = pd.DataFrame(cols, index=A.var_names).loc[ref.index, types]; r = r.loc[:, r.notna().all() & (r.sum() > 0)]
        refs[ds] = r / r.sum() * 1e6
    pickle.dump({'refs': refs}, open(pk, 'wb'))
gs = pd.read_csv(B + 'processed/genetics/gene_genetic_support.csv', low_memory=False)
hm = pd.read_csv(OUT + 'genetic_symbol_harmonisation.csv')
G = gs.merge(hm[['symbol', 'entrez', 'symbol_harmonised']], on=['symbol', 'entrez'], how='left')
G['sym_h'] = G.symbol_harmonised.fillna(G.symbol); G = G.drop_duplicates('sym_h'); G['chr'] = G.chr.astype(str)
gl = pd.read_csv(B + 'meta/signature_genes_long.csv'); sa = pd.read_csv(B + 'meta/signature_atlas_full.csv')
gl = gl[(gl.stage == 'final') & gl.hgnc_symbol.notna() & (gl.hgnc_symbol != '') & (gl.hgnc_mapping != 'ambiguous_alias') & gl.pmid.isin(sa[sa.eligible == 'yes'].pmid)]
SETS = {'strict': set(G[G.support_tier == 'strict'].sym_h), 'intermediate+strict': set(G[G.support_tier.isin(['intermediate', 'strict'])].sym_h),
        'MAGMA_bonf_AAAgen': set(G[G.magma_bonf_aaagen == True].sym_h), 'FinnGen_FDR05': set(G[G.magma_fdr_finngen < 0.05].sym_h),
        'published_signature_genes': set(gl.hgnc_symbol)}
SETS['FinnGen_FDR05_not_AAAgen_bonf'] = SETS['FinnGen_FDR05'] - SETS['MAGMA_bonf_AAAgen']
Gc = G.set_index('sym_h')[['chr', 'start37', 'stop37']]
def comp2(r, minc=None):
    if minc is not None: r = r[(r.max(1) >= minc)]
    r = r[r.sum(1) > 0]; spec = r.div(r.sum(1), axis=0); top = spec.idxmax(1)
    return pd.DataFrame({'top': top, 'stromal': top.isin(STROMAL), 'stromal_spec': spec[STROMAL].sum(1)})
def make_loci(genes, win=1_000_000):
    d = Gc.loc[[x for x in genes if x in Gc.index]].copy().sort_values(['chr', 'start37']); lid = []; cur = -1; pc = None; pe = -1e18
    for c, s, e in d[['chr', 'start37', 'stop37']].itertuples(index=False):
        if c != pc or s - pe > win: cur += 1; pe = e
        else: pe = max(pe, e)
        pc = c; lid.append(cur)
    d['locus'] = lid; return d
def universe(refname, cpmf, match='mean'):
    c = comp2(refs[refname], 1 if cpmf else None); u = c.loc[c.index.intersection(Gc.index)].copy(); ri = refs['integrated_atlas']
    mv = {'mean': ri.mean(1), 'max': ri.max(1), 'median': ri.median(1)}[match]
    u['dec'] = pd.qcut(np.log1p(mv.reindex(u.index)).rank(method='first'), 10, labels=False)
    u = u.join(Gc).sort_values(['chr', 'start37']); return u
def prep_blocks(u):
    st = u.stromal.values.astype(float); dec = u.dec.values.astype(float); spec = u.stromal_spec.values
    ends = pd.Series(np.arange(len(u))).groupby(u.chr.values).transform('max').values
    return dict(cs=np.r_[0, np.cumsum(st)], cd=np.r_[0, np.cumsum(dec)], csp=np.r_[0, np.cumsum(spec)], ends=ends, n=len(u), cache={})
def block_starts(P, k):
    if k not in P['cache']:
        s = np.arange(P['n']); s = s[(s + k - 1) <= P['ends']]; md = np.rint((P['cd'][s + k] - P['cd'][s]) / k).astype(int)
        P['cache'][k] = {d: s[md == d] for d in np.unique(md)}
    return P['cache'][k]
def locus_perm(u, P, lo, n):
    T = np.zeros(n); S = np.zeros(n); L = 0
    for _, d in lo.groupby('locus'):
        k = len(d); md = int(np.rint(u.loc[d.index, 'dec'].mean())); byd = block_starts(P, k); cand = byd.get(md)
        if cand is None or len(cand) == 0:
            keys = np.array(list(byd.keys())); cand = byd[keys[np.argmin(abs(keys - md))]]
        s = rng.choice(cand, n); T += (P['cs'][s + k] - P['cs'][s]) / k; S += (P['csp'][s + k] - P['csp'][s]) / k; L += 1
    return T / L, S / L
def gene_matched_null(u, genes, n):
    pools = {d: np.where(u.dec.values == d)[0] for d in range(10)}; decs = u.loc[genes, 'dec'].values; st = u.stromal.values; sp_ = u.stromal_spec.values
    T = np.zeros(n); S = np.zeros(n)
    for d, cnt in zip(*np.unique(decs, return_counts=True)):
        idx = rng.choice(pools[d], (n, cnt)); T += st[idx].sum(1); S += sp_[idx].sum(1)
    return T / len(genes), S / len(genes)
def onepl_matched_null(u, lo, n):
    pools = {d: np.where(u.dec.values == d)[0] for d in range(10)}; st = u.stromal.values
    md = lo.groupby('locus').apply(lambda d: int(np.rint(u.loc[d.index, 'dec'].mean())), include_groups=False).values; T = np.zeros(n)
    for d, cnt in zip(*np.unique(md, return_counts=True)):
        idx = rng.choice(pools[d], (n, cnt)); T += st[idx].sum(1)
    return T / len(md)
def locus_stats(u, lo):
    x = u.loc[lo.index].assign(locus=lo.locus.values); a = x.groupby('locus').agg(f=('stromal', 'mean'), s=('stromal_spec', 'mean')); return a.f.mean(), a.s.mean(), a
p_up = lambda null, o: (1 + np.sum(null >= o - 1e-12)) / (len(null) + 1)
p_dn = lambda null, o: (1 + np.sum(null <= o + 1e-12)) / (len(null) + 1)
def logit(p): p = np.clip(p, 1e-6, 1 - 1e-6); return np.log(p / (1 - p))
rows, contr, store = [], [], {}; NULLS = {}
GEN = ['strict', 'intermediate+strict', 'MAGMA_bonf_AAAgen', 'FinnGen_FDR05', 'FinnGen_FDR05_not_AAAgen_bonf']
for refname in refs:
    for cpmf in [False, True]:
        u = universe(refname, cpmf); P = prep_blocks(u); bg = u.stromal.mean()
        for setname, gset in SETS.items():
            for excl in (['none', 'excl_systemic_loci'] if setname != 'published_signature_genes' else ['none']):
                genes = [x for x in gset if x in u.index]; lo = make_loci(genes)
                if excl == 'excl_systemic_loci':
                    bad = lo[lo.index.isin(SYS_REQ)].locus.unique(); lo = lo[~lo.locus.isin(bad)]; genes = list(lo.index)
                n = len(genes)
                if n < 3: continue
                ins = u.index.isin(genes); a = u.stromal[ins].sum(); b = n - a; c = u.stromal[~ins].sum(); d = (~ins).sum() - c
                OR, pf = fisher_exact([[a, b], [c, d]]); fo = a / n
                gT, _ = gene_matched_null(u, genes, N); T, S, lt = locus_stats(u, lo); lT, lS = locus_perm(u, P, lo, N); oT = onepl_matched_null(u, lo, N)
                store[(refname, cpmf, setname, excl)] = (T, lT, lt); NULLS[(refname, cpmf, setname, excl)] = dict(gene_obs=fo, gene_null=gT, locus_obs=T, locus_null=lT)
                rows.append(dict(reference=refname, cpm_filter_ge1=cpmf, gene_set=setname, exclusion=excl, n_genes=n, n_loci_1Mb=lt.shape[0], background_frac=bg,
                    frac_stromal=fo, naive_OR=OR, naive_fisher_p=pf, exprmatched_null_frac=gT.mean(), exprmatched_null_q025=np.quantile(gT, .025),
                    exprmatched_null_q975=np.quantile(gT, .975), exprmatched_OR=np.exp(logit(fo) - logit(gT.mean())), exprmatched_p_stromal=p_up(gT, fo),
                    exprmatched_p_immune=p_dn(gT, fo), locus_frac_stromal=T, locusperm_null_frac=lT.mean(), locusperm_null_q025=np.quantile(lT, .025),
                    locusperm_null_q975=np.quantile(lT, .975), locusperm_OR=np.exp(logit(T) - logit(lT.mean())), locusperm_p_stromal=p_up(lT, T),
                    locusperm_p_immune=p_dn(lT, T), onepl_null_frac=oT.mean(), onepl_p_stromal=p_up(oT, T), onepl_p_immune=p_dn(oT, T),
                    stromal_spec_mean=u.loc[genes, 'stromal_spec'].mean(), locus_stromal_spec=S, locusperm_null_spec=lS.mean(),
                    locusperm_spec_p_stromal=p_up(lS, S), locusperm_spec_p_immune=p_dn(lS, S)))
        for gsn in GEN:
            for excl in ['none', 'excl_systemic_loci']:
                kg = (refname, cpmf, gsn, excl); ks = (refname, cpmf, 'published_signature_genes', 'none')
                if kg not in store: continue
                Tg, lTg, ltg = store[kg]; Ts, lTs, lts = store[ks]; Dobs = Tg - Ts; Dnull = lTg - rng.permutation(lTs)
                bs = [(ltg.f.sample(len(ltg), replace=True, random_state=int(rng.integers(1e9))).mean() - lTg.mean()) -
                      (lts.f.sample(len(lts), replace=True, random_state=int(rng.integers(1e9))).mean() - lTs.mean()) for _ in range(2000)]
                contr.append(dict(reference=refname, cpm_filter_ge1=cpmf, genetic_set=gsn, exclusion=excl, locus_frac_genetic=Tg, locus_frac_signature=Ts,
                    diff_obs=Dobs, diff_null_mean=Dnull.mean(), p_diff_locusperm=p_up(Dnull, Dobs), excess_difference=(Tg - lTg.mean()) - (Ts - lTs.mean()),
                    excess_difference_lo=np.quantile(bs, .025), excess_difference_hi=np.quantile(bs, .975), logOR_genetic_vs_signature=logit(Tg) - logit(Ts)))
pd.DataFrame(rows).to_csv(OUT2 + 'analysis05_rerun_locus_exprmatched.csv', index=False); pd.DataFrame(contr).to_csv(OUT2 + 'analysis05_rerun_contrast.csv', index=False)
pickle.dump(NULLS, open(OUT2 + 'analysis05_null_vectors.pkl', 'wb')); raise SystemExit(0)
pd.DataFrame(contr).to_csv(OUT + 'analysis05_compartment_contrast_locusaware.csv', index=False)
rows2 = []
for match in ['max', 'median']:
    for refname in refs:
        u = universe(refname, False, match); P = prep_blocks(u)
        for setname in ['intermediate+strict', 'MAGMA_bonf_AAAgen', 'strict', 'FinnGen_FDR05', 'published_signature_genes']:
            genes = [x for x in SETS[setname] if x in u.index]; lo = make_loci(genes); fo = u.loc[genes, 'stromal'].mean()
            gT, _ = gene_matched_null(u, genes, N); T, S, lt = locus_stats(u, lo); lT, _ = locus_perm(u, P, lo, N)
            rows2.append(dict(match_on=match, reference=refname, gene_set=setname, n_genes=len(genes), frac_stromal=fo, exprmatched_null_frac=gT.mean(),
                exprmatched_p_stromal=p_up(gT, fo), exprmatched_p_immune=p_dn(gT, fo), locus_frac_stromal=T, locusperm_null_frac=lT.mean(),
                locusperm_p_stromal=p_up(lT, T), locusperm_p_immune=p_dn(lT, T)))
pd.DataFrame(rows2).to_csv(OUT + 'analysis05_compartment_matching_variants.csv', index=False)
print('done', len(rows), len(contr), len(rows2))
