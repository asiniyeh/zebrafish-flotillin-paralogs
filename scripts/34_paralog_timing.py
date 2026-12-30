"""Do flot2a and flot2b respond differently to optic nerve crush (GSE289140)? Each time point against uninjured RGCs.
Two tests on log2 normalised counts, both with RNA-extraction batch: the gene x injury model of 14_onc_raw_batch.R, and a
paired test of the within-sample log-ratio. Needs the GSE289140 files from 00_download.sh. Output: out/matched/paralog_timing.tsv"""
import glob, gzip, os, re
import numpy as np, pandas as pd
from scipy import stats
D, O = 'data/expr/onc', 'out/matched'; os.makedirs(O, exist_ok=True)
F = sorted(glob.glob(f'{D}/raw/*readcounts*tab.gz')); gsm = [os.path.basename(f).split('_')[0] for f in F]
lab = [re.sub(r'(\.tab)?\.tab\.gz$', '', re.sub(r'^GSM\d+_readcounts_', '', os.path.basename(f))) for f in F]
M = pd.concat([pd.read_csv(f, sep='\t', header=None, index_col=0)[1] for f in F], axis=1); M.columns = lab; M = M[~M.index.str.startswith('N_')]   # unstranded
sm = gzip.open(f'{D}/series_matrix.txt.gz', 'rt').read().splitlines(); cells = lambda l: [x.strip('"') for x in l.split('\t')[1:]]
b = dict(zip(cells(next(l for l in sm if l.startswith('!Sample_geo_accession'))), cells(next(l for l in sm if l.startswith('!Sample_characteristics_ch1') and 'batch:' in l))))
batch = np.array([b[g].endswith('2') for g in gsm]) * 1.; tp = np.array([re.sub(r'_\d+$', '', l) for l in lab])
K = M[(M >= 10).sum(axis=1) >= 5]; L = np.log(K.where(K > 0)); w = L.notna().all(axis=1); N = K / np.exp(L[w].sub(L[w].mean(axis=1), axis=0).median())   # DESeq2 size factors
y = {g: np.log2(N.loc[i] + 1).values for g, i in (('a', 'ENSDARG00000004830'), ('b', 'ENSDARG00000069774'))}
def last(y, X):
    c = np.linalg.pinv(X) @ y; df = len(y) - np.linalg.matrix_rank(X); se = np.sqrt(((y - X @ c) ** 2).sum() / df * np.linalg.pinv(X.T @ X)[-1, -1])
    return c[-1], se, df, 2 * stats.t.sf(abs(c[-1] / se), df)
rows = []
for t in ('1dpi', '3dpi', '6dpi', '10dpi', '14dpi'):
    s = (tp == 'naive') | (tp == t); inj = (tp[s] == t) * 1.; one = np.ones(s.sum()); X = np.column_stack([one, batch[s], inj]); g = np.r_[0 * one, one]; i2 = np.r_[inj, inj]
    m = last(np.r_[y['a'][s], y['b'][s]], np.column_stack([np.vstack([X[:, :2]] * 2), g, i2, g * i2])); p = last((y['b'] - y['a'])[s], X); h = stats.t.ppf(.975, p[2]) * p[1]
    rows.append([t, m[0], m[3], p[0], p[0] - h, p[0] + h, p[3]])
R = pd.DataFrame(rows, columns=['time', 'extra_change_flot2b_log2', 'p_interaction', 'paired_difference_log2', 'ci_low', 'ci_high', 'p_paired']); R.insert(3, 'p_interaction_BH', stats.false_discovery_control(R.p_interaction))
R.round(4).to_csv(f'{O}/paralog_timing.tsv', sep='\t', index=False); print(R.round(3).to_string(index=False))
