"""Uncertainty of the zebrafish-gar comparison (Table S8i) and of the tissue-specificity index tau (Table S8j). Run after 33.
S8i: root-mean-square difference (RMSD) to gar of one copy minus that of the summed copies; tissues resampled with replacement,
and each tissue left out in turn. S8j: tau over 12 tissues from individual libraries (log2 of mean TPM + 1); libraries resampled
within tissues. Percentile intervals, 10,000 resamples, fixed seed. Outputs: out/matched/gar_comparison_ci.tsv, tau_ci.tsv"""
import numpy as np, pandas as pd
O, N = 'out/matched', 10000; rng = np.random.default_rng(1); ci = lambda x: np.percentile(x, [2.5, 97.5])
def rmsd(X):
    """X: (..., tissues, [copy, sum, gar]). Each gene is centred on its own mean first. Returns RMSD of the copy and of the sum."""
    q = X - X.mean(-2, keepdims=True); return [np.sqrt(((q[..., i] - q[..., 2]) ** 2).mean(-1)) for i in (0, 1)]
rows = []
for f, name in (('phylofish', 'PhyloFish'), ('multi_study', 'multi-study')):
    d = pd.read_csv(f'{O}/gar_comparison_{f}.tsv', sep='\t', index_col=0)
    for k in '12':
        for c in 'ab':
            X = d[[f'flot{k}{c}', 'sum' + k, 'FLOT' + k]].values; n = len(X); one, both = rmsd(X)
            b = rmsd(X[rng.integers(0, n, (N, n))]); loo = [np.subtract(*rmsd(np.delete(X, j, 0))) for j in range(n)]
            rows.append([name, 'flot' + k, f'flot{k}{c} minus sum', n, one, both, one - both, *ci(b[0] - b[1]), min(loo), max(loo)])
A = pd.DataFrame(rows, columns=['comparison', 'pair', 'contrast', 'tissues', 'rmsd_single_copy', 'rmsd_summed_copies', 'difference', 'ci_low', 'ci_high', 'min_leaving_out_one_tissue', 'max_leaving_out_one_tissue'])
A.round(2).to_csv(f'{O}/gar_comparison_ci.tsv', sep='\t', index=False); print(A.round(2).to_string(index=False))
G = ['flot1a', 'flot1b', 'flot2a', 'flot2b']; Z = pd.read_csv(f'{O}/zebrafish_libraries.tsv', sep='\t'); T = [x[G].values for _, x in Z.groupby('tissue')]
def tau(M):
    """M: (..., tissues, genes), mean TPM."""
    L = np.log2(M + 1); return (1 - L / L.max(-2, keepdims=True)).sum(-2) / (L.shape[-2] - 1)
obs = tau(np.stack([x.mean(0) for x in T])); B = tau(np.stack([x[rng.integers(0, len(x), (N, len(x)))].mean(1) for x in T], axis=1))
rows = [[g, obs[i], *ci(B[:, i])] for i, g in enumerate(G)] + [[f'{G[i]} minus {G[j]}', obs[i] - obs[j], *ci(B[:, i] - B[:, j])] for i, j in ((0, 1), (3, 2))]
C = pd.DataFrame(rows, columns=['gene_or_contrast', 'tau_or_difference', 'ci_low', 'ci_high']); C.round(3).to_csv(f'{O}/tau_ci.tsv', sep='\t', index=False); print(C.round(3).to_string(index=False))