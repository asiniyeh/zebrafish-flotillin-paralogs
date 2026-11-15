"""Bootstrap intervals for the paralog-share metric in Daniocell (review response).
Share = mean CP10K of copy x / (mean CP10K of x + mean CP10K of its paralog) per tissue.
Resampling unit = sequencing library ('sample'; pools of embryos), 1000 replicates; percentile 95% interval.
Output: out/expr/daniocell_share_bootstrap.tsv"""
import gzip, numpy as np, pandas as pd
D = 'data/expr/daniocell'
cells = [l.strip().strip('"') for l in gzip.open(f'{D}/counts_cols_cells.txt.gz', 'rt')]
meta = pd.read_csv(f'{D}/metadata.tsv.gz', sep='\t', low_memory=False).set_index('cell').reindex(cells)
X = np.zeros((len(cells), 4), dtype=np.float64); gi = {8424: 0, 8425: 1, 8426: 2, 8427: 3}
with open(f'{D}/flot_counts.mtx') as f:
    next(f); next(f)
    for line in f:
        r, c, v = line.split(); X[int(c) - 1, gi[int(r)]] = float(v)
ok = meta['nUMI'].notna().values
cp = X[ok] / meta['nUMI'].values[ok, None] * 1e4
m = meta[ok]
rng = np.random.default_rng(20261115)
rows = []
for t, idx in m.groupby('tissue.name').indices.items():
    samp = m['sample'].values[idx]; us = np.unique(samp)
    S = np.array([cp[idx][samp == s].sum(0) for s in us]); N = np.array([(samp == s).sum() for s in us])
    est = S.sum(0) / N.sum()
    bs = []
    for _ in range(1000):
        pick = rng.integers(0, len(us), len(us)); mu = S[pick].sum(0) / N[pick].sum(); bs.append(mu)
    bs = np.array(bs)
    f1 = lambda mu: mu[..., 0] / (mu[..., 0] + mu[..., 1]); f2 = lambda mu: mu[..., 3] / (mu[..., 2] + mu[..., 3])
    rows.append(dict(tissue=t, n_cells=int(N.sum()), n_libraries=len(us),
                     flot1a_share=round(float(f1(est)), 3), flot1a_lo=round(float(np.nanpercentile(f1(bs), 2.5)), 3), flot1a_hi=round(float(np.nanpercentile(f1(bs), 97.5)), 3),
                     flot2b_share=round(float(f2(est)), 3), flot2b_lo=round(float(np.nanpercentile(f2(bs), 2.5)), 3), flot2b_hi=round(float(np.nanpercentile(f2(bs), 97.5)), 3)))
out = pd.DataFrame(rows).sort_values('flot1a_share', ascending=False)
out.to_csv('out/expr/daniocell_share_bootstrap.tsv', sep='\t', index=False)
pd.set_option('display.width', 220); print(out.to_string(index=False))
