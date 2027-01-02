"""Flotillin expression by cell state and by stage in the Daniocell atlas (run after 44 and 45). S8e: post-mitotic neurons,
proliferating progenitors and intermediate clusters of script 45, all stages and three stage groups with at least 300 cells.
S8h: the 14 stage groups of the whole atlas. Levels are UMIs of the gene per total UMIs; intervals are 95% percentile intervals
from 2,000 bootstrap resamples of sequencing libraries. Output: out/expr/neurons_progenitors.tsv, out/expr/maternal_daniocell.tsv"""
import numpy as np, pandas as pd
D, O = 'data/expr/daniocell', 'out/expr'; G = ['flot1a', 'flot1b', 'flot2a', 'flot2b']; rng = np.random.default_rng(20261230)
M = pd.read_csv(f'{D}/metadata.tsv.gz', sep='\t', usecols=['cell', 'sample', 'nUMI', 'stage.group', 'tissue.name', 'clust']).set_index('cell')
C = pd.read_csv(f'{D}/selected_counts.tsv.gz', sep='\t').pivot(index='cell', columns='gene', values='count').reindex(M.index)[G].fillna(0); M[G] = C; M['stage.group'] = M['stage.group'].str.strip()
K = pd.read_csv(f'{O}/neural_clusters.tsv', sep='\t', index_col=0)['class']; M['class'] = M.clust.map(K)
def boot(m):
    """Levels (share of all UMIs) in the cells of m, and in 2,000 resamples of its libraries."""
    L = m.groupby('sample')[G + ['nUMI']].sum().values; B = L[rng.integers(0, len(L), (2000, len(L)))].sum(1); E = L.sum(0); return E[:4] / E[4], B[:, :4] / B[:, 4:], len(L), E[:4].sum()
f1, f2 = (lambda x: x[..., 0] / (x[..., 0] + x[..., 1])), (lambda x: x[..., 3] / (x[..., 2] + x[..., 3]))
def ci(f, e, b, d): lo, hi = np.nanpercentile(f(b), [2.5, 97.5]); return f'{f(e):.{d}f} ({lo:.{d}f}-{hi:.{d}f})'
rows = []
for t in ('neural', 'eye', 'glial'):
    for c in ('post-mitotic neuron', 'proliferating progenitor', 'intermediate'):
        q = M[(M['tissue.name'] == t) & (M['class'] == c)]
        for s in ('all', '24-34', '48-58', '96-106'):
            m = q if s == 'all' else q[q['stage.group'] == s]
            if len(m) < 300: continue
            e, b, n, _ = boot(m); rows.append([t, c, s, q.clust.nunique(), len(m), n, *(e * 1e4).round(3), ci(f1, e, b, 2), ci(f2, e, b, 2)])
pd.DataFrame(rows, columns=['tissue', 'class', 'stage_hpf', 'clusters', 'cells', 'libraries', *[g + '_per_10k' for g in G], 'flot1a_share', 'flot2b_share']).to_csv(f'{O}/neurons_progenitors.tsv', sep='\t', index=False)
rows = []
for s in sorted(M['stage.group'].unique(), key=lambda s: int(s.split('-')[0])):
    m = M[M['stage.group'] == s]; e, b, n, u = boot(m); e, b = e * 1e6, b * 1e6
    rows.append([s, n, len(m), int(u), ci(f1, e, b, 3), ci(f2, e, b, 3), *[ci(f, e, b, 1) for f in (lambda x: x[..., 0] + x[..., 1], lambda x: x[..., 2] + x[..., 3], *[lambda x, i=i: x[..., i] for i in range(4)])]])
pd.DataFrame(rows, columns=['stage_hpf', 'libraries', 'cells', 'flotillin_UMIs', 'flot1a_share', 'flot2b_share', 'flot1_total', 'flot2_total', *G]).to_csv(f'{O}/maternal_daniocell.tsv', sep='\t', index=False); print(len(rows), 'stage groups')
