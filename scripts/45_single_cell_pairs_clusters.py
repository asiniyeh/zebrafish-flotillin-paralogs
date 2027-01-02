"""Single-cell tables of the Daniocell atlas (run after 44). S8c: are two flotillins detected in the same cells? Mantel-Haenszel
odds ratios (Robins-Breslow-Greenland intervals), comparing cells within a cluster and a twentieth of sequencing depth, and also
within a library. S8d: flotillin counts and marker genes in each neural, eye and glial cluster, with a class set from the markers.
Output: out/expr/cooccurrence.tsv, out/expr/neural_clusters.tsv"""
import os
import numpy as np, pandas as pd
D, O = 'data/expr/daniocell', 'out/expr'; os.makedirs(O, exist_ok=True); G = ['flot1a', 'flot1b', 'flot2a', 'flot2b']
MARK = ['elavl3', 'snap25a', 'gap43', 'pcna', 'sox2', 'her4.1', 'gfap', 'slc17a6b', 'gad2', 'rbpms2b', 'isl2b', 'crx', 'vsx1', 'mbpa']
M = pd.read_csv(f'{D}/metadata.tsv.gz', sep='\t', usecols=['cell', 'sample', 'nUMI', 'stage.integer', 'tissue.name', 'clust']).set_index('cell')
C = pd.read_csv(f'{D}/selected_counts.tsv.gz', sep='\t').pivot(index='cell', columns='gene', values='count').reindex(M.index).fillna(0)
# S8c
M['depth'] = pd.qcut(M.nUMI.rank(method='first'), 20, labels=False)
def mh(a, b, *strata):
    """Expected cells with both genes if independent within strata, odds ratio and 95% interval."""
    s = pd.DataFrame({i: x.values for i, x in enumerate(strata)}).groupby(list(range(len(strata)))).ngroup().values; k = s.max() + 1
    f = lambda w: np.bincount(s, w, k).astype(float); A, B, c, d = f(a & b), f(a & ~b), f(~a & b), f(~a & ~b); n = A + B + c + d
    P, Q, R, S = (A + d) / n, (B + c) / n, A * d / n, B * c / n; r, q = R.sum(), S.sum(); o = r / q
    e = 1.96 * np.sqrt((P * R).sum() / (2 * r * r) + (P * S + Q * R).sum() / (2 * r * q) + (Q * S).sum() / (2 * q * q))
    return ((A + B) * (A + c) / n).sum(), o, o * np.exp(-e), o * np.exp(e)
TISSUES = ['neural', 'eye', 'glial', 'epidermis', 'periderm', 'mesenchyme', 'muscle', 'hematopoietic', 'endoderm', 'taste', 'ionocytes']
PAIRS = [(0, 1), (2, 3), (0, 2), (0, 3), (1, 2), (1, 3)]; rows = []
def line(t, sel, i, j, depth_only=False):
    m = M[sel]; a, b = (C[G[x]][sel].values > 0 for x in (i, j)); v = mh(a, b, m.depth) if depth_only else mh(a, b, m.clust, m.depth); w = [''] * 3 if depth_only else [round(x, 2) for x in mh(a, b, m.clust, m.depth, m['sample'])[1:]]
    rows.append([t, len(m), G[i], G[j], round(100 * a.mean(), 1), round(100 * b.mean(), 1), (a & b).sum(), round(v[0]) if depth_only else round(v[0], 1), *[round(x, 2) for x in v[1:]], *w])
for t in ['all cells'] + TISSUES:
    for i, j in PAIRS: line(t, (M['tissue.name'] == t) | (t == 'all cells'), i, j)
for t in TISSUES[:3]: line(f'{t}, depth only', M['tissue.name'] == t, 0, 1, True)
pd.DataFrame(rows, columns=['tissue', 'cells', 'gene1', 'gene2', 'gene1_pct', 'gene2_pct', 'both', 'expected', 'odds_ratio', 'ci_low', 'ci_high', 'odds_ratio_library', 'library_ci_low', 'library_ci_high']).to_csv(f'{O}/cooccurrence.tsv', sep='\t', index=False)
# S8d
s = M['tissue.name'].isin(TISSUES[:3]); g = M[s].groupby('clust'); U = C[s].groupby(M.clust[s]).sum(); T = g.nUMI.sum()
d = pd.DataFrame({'tissue': g['tissue.name'].first(), 'class': '', 'cells': g.size(), 'libraries': g['sample'].nunique(), 'median_stage_hpf': g['stage.integer'].median()})
for x in G: d[x + '_UMIs'] = U[x].astype(int)
d['flot1a_share'] = (U.flot1a / (U.flot1a + U.flot1b)).round(3); d['flot2b_share'] = (U.flot2b / (U.flot2a + U.flot2b)).round(3); K = U[MARK].div(T, axis=0) * 1e6
d['class'] = np.select([(K.elavl3 + K.snap25a > 1000) & (K.pcna < 200), (K.pcna > 500) & (K.elavl3 < 600)], ['post-mitotic neuron', 'proliferating progenitor'], 'intermediate')
for x in MARK: d[x] = K[x].round(1)
d.loc[(U.flot1a / (U.flot1a + U.flot1b)).sort_values(ascending=False, kind='stable').index].rename_axis('cluster').to_csv(f'{O}/neural_clusters.tsv', sep='\t'); print(d.groupby(['tissue', 'class']).size().to_string())
