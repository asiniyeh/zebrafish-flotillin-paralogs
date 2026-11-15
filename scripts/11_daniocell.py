"""Flotillin paralog expression in the Daniocell atlas (GSE223922; Sur et al. 2023, 3-120 hpf).
Per cell: counts per 10,000 UMI (CP10K). Summaries by tissue (tissue.name), by cluster (clust) and by stage.
Rows 8424-8427 of the matrix = flot1a, flot1b, flot2a, flot2b (checked against the gene list)."""
import gzip, numpy as np, pandas as pd
D = './data/expr/daniocell'; O = './out/expr'
genes = [l.strip().strip('"') for l in gzip.open(f'{D}/counts_rows_genes.txt.gz', 'rt')]
rows = {8424: 'flot1a', 8425: 'flot1b', 8426: 'flot2a', 8427: 'flot2b'}
for r, g in rows.items():
    assert genes[r - 1] == g, (r, genes[r - 1])
cells = [l.strip().strip('"') for l in gzip.open(f'{D}/counts_cols_cells.txt.gz', 'rt')]
meta = pd.read_csv(f'{D}/metadata.tsv.gz', sep='\t', low_memory=False).set_index('cell')
meta = meta.reindex(cells)
print('cells', len(cells), 'with metadata', meta['nUMI'].notna().sum())
X = np.zeros((len(cells), 4), dtype=np.float32)
gi = {8424: 0, 8425: 1, 8426: 2, 8427: 3}
with open(f'{D}/flot_counts.mtx') as f:
    next(f); next(f)
    for line in f:
        r, c, v = line.split()
        X[int(c) - 1, gi[int(r)]] = float(v)
G = ['flot1a', 'flot1b', 'flot2a', 'flot2b']
df = pd.DataFrame(X, columns=G, index=cells)
cp = df.div(meta['nUMI'], axis=0) * 1e4
cp = cp[meta['nUMI'].notna()]
m = meta.loc[cp.index]

def summarise(key):
    grp = cp.groupby(m[key])
    out = pd.concat({'mean_cp10k': grp.mean(), 'pct_expr': grp.apply(lambda x: (x > 0).mean() * 100)}, axis=1)
    out['n_cells'] = grp.size()
    return out

tis = summarise('tissue.name'); tis.to_csv(f'{O}/daniocell_by_tissue.tsv', sep='\t')
clu = summarise('clust'); clu.to_csv(f'{O}/daniocell_by_cluster.tsv', sep='\t')
stg = summarise('stage.group'); stg.to_csv(f'{O}/daniocell_by_stagegroup.tsv', sep='\t')
pd.set_option('display.width', 200); pd.set_option('display.max_rows', 60)
print(tis['mean_cp10k'].round(2).assign(n=tis['n_cells']).sort_values('flot1a', ascending=False))
print(stg['mean_cp10k'].round(2).assign(n=stg['n_cells']))
# paralog share within each tissue: fraction of flot1 signal from flot1a, flot2 signal from flot2a
share = pd.DataFrame({'flot1a_share_of_flot1': tis[('mean_cp10k', 'flot1a')] / (tis[('mean_cp10k', 'flot1a')] + tis[('mean_cp10k', 'flot1b')]),
                      'flot2a_share_of_flot2': tis[('mean_cp10k', 'flot2a')] / (tis[('mean_cp10k', 'flot2a')] + tis[('mean_cp10k', 'flot2b')])}).round(2)
share.to_csv(f'{O}/daniocell_paralog_share_by_tissue.tsv', sep='\t')
print(share.sort_values('flot1a_share_of_flot1', ascending=False))
