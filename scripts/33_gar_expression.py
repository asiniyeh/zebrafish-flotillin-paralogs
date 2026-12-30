"""Adult expression in individual libraries, and comparison of the zebrafish copies with the single-copy genes of spotted gar.
Input: NCBI's gene-level TPM for the RNA-seq runs in its RefSeq annotation releases. Outputs in out/matched/."""
import os, re, urllib.request
import numpy as np, pandas as pd
D, O = 'data/ncbi_expr', 'out/matched'; os.makedirs(D, exist_ok=True); os.makedirs(O, exist_ok=True)
B = 'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/'
REL = {'gar': B + '040/954/835/GCF_040954835.1_fLepOcu1.hap2/GCF_040954835.1-RS_2024_09_',
       'zebrafish': B + '052/040/795/GCF_052040795.1_GRCz12ab/GCF_052040795.1-RS_2026_07_'}
ID = {'FLOT1': 'GeneID:138242980', 'FLOT2': 'GeneID:102694252', 'flot1a': 'GeneID:561345', 'flot1b': 'GeneID:245697', 'flot2a': 'GeneID:245698', 'flot2b': 'GeneID:393612'}
STUDIES = ['PRJNA255848', 'PRJNA263496', 'PRJNA553572', 'PRJNA721381', 'PRJEB37848', 'PRJNA970210', 'PRJNA672100']
TISSUES = dict(brain='brain', gill='gill', heart='heart', intestine='intestine', kidney='kidney', liver='liver', muscle='muscle', skin='skin', testis='testis', ovary='ovary', bones='bone', eye='eye', retina='eye')
def tissue(label):
    l = label.lower()
    if 'embryonic' in l or ',' in l.split('(')[0]: return None        # embryonic tissue, pooled organs
    return next((v for k, v in TISSUES.items() if k in l), None)
def load(sp):
    out = []
    for f in ('normalized_gene_expression_counts.txt.gz', 'rnaseq_runs.txt'):
        p = f'{D}/{sp}_{f}'; out.append(p)
        if not os.path.exists(p): urllib.request.urlretrieve(REL[sp] + f, p)
    T = pd.read_csv(out[0], sep='\t', low_memory=False).set_index('GeneID'); T = T[[c for c in T.columns if re.match('[SED]RR', c)]].astype(float)
    R = pd.read_csv(out[1], sep='\t', dtype=str).rename(columns={'SRA run accession': 'run', 'Sample Name': 'sample', 'Bioproject Accession': 'study'})[['run', 'sample', 'study']]
    R['tissue'] = R['sample'].map(tissue); return T, R.set_index('run')
def scaled(T):
    """Median-ratio scaling over genes above 1 TPM in more than 90% of libraries."""
    L = np.log(T.where(T > 1)); w = L.notna().mean(axis=1) > .9
    return T / np.exp(L[w].sub(L[w].mean(axis=1), axis=0).median())
def profile(N, R, studies):
    r = R[R.study.isin(studies) & R.tissue.notna()]; L = np.log2(N + .5)
    return pd.concat([L[d.index].T.groupby(d.tissue).mean().T for _, d in r.groupby('study')], keys=range(r.study.nunique())).groupby(level=1).mean()
(TG, RG), (TZ, RZ) = load('gar'), load('zebrafish')
RG.join(TG.loc[[ID['FLOT1'], ID['FLOT2']]].T.set_axis(['FLOT1', 'FLOT2'], axis=1)).round(2).to_csv(f'{O}/gar_libraries.tsv', sep='\t')
g4 = ['flot1a', 'flot1b', 'flot2a', 'flot2b']
Z = RZ[RZ.study.isin(STUDIES) & RZ.tissue.notna()].join(TZ.loc[[ID[g] for g in g4]].T.set_axis(g4, axis=1)); Z.round(2).to_csv(f'{O}/zebrafish_libraries.tsv', sep='\t')
Z['share1a'] = Z.flot1a / (Z.flot1a + Z.flot1b); Z['share2b'] = Z.flot2b / (Z.flot2a + Z.flot2b); b = Z[Z.tissue == 'brain']; o = Z[~Z.tissue.isin(['brain', 'eye'])]
print(f'{len(Z)} zebrafish libraries, {Z.study.nunique()} studies, {len(RG)} gar libraries')
print(f'brain: n = {len(b)}, {b.study.nunique()} studies, flot1a share {b.share1a.min():.3f}-{b.share1a.max():.3f}, flot2b share {b.share2b.min():.3f}-{b.share2b.max():.3f}')
print(f'other tissues without eye: n = {len(o)}, flot1a share median {o.share1a.median():.3f}')
NG, NZ = scaled(TG), scaled(TZ)
for f in '12': NZ.loc['sum' + f] = NZ.loc[ID[f'flot{f}a']] + NZ.loc[ID[f'flot{f}b']]
res = []
for name, pg, pz in (('phylofish', ['PRJNA255881'], ['PRJNA255848']), ('multi_study', ['PRJNA247500'], STUDIES)):
    a, z = profile(NG, RG, pg), profile(NZ, RZ, pz); T = [t for t in a.columns if t in z.columns]
    d = pd.DataFrame({**{g: a.loc[ID[g], T] for g in ('FLOT1', 'FLOT2')}, **{g: z.loc[ID[g], T] for g in g4}, 'sum1': z.loc['sum1', T], 'sum2': z.loc['sum2', T]}); d.index.name = 'tissue'
    d.round(4).to_csv(f'{O}/gar_comparison_{name}.tsv', sep='\t')
    rmsd = lambda x, y: np.sqrt((((x - x.mean()) - (y - y.mean())) ** 2).mean())
    for f in '12':
        c = [f'flot{f}a', f'flot{f}b', 'sum' + f]; loo = [min(c, key=lambda q: rmsd(d.drop(t)[q], d.drop(t)['FLOT' + f])) for t in T]
        o_ = [t for t in T if t != 'brain']
        for q in c: res.append([name, 'FLOT' + f, q, len(T), round(rmsd(d[q], d['FLOT' + f]), 3), loo.count(q), round(d.loc['brain', q] - d.loc[o_, q].mean(), 2), round(d.loc['brain', 'FLOT' + f] - d.loc[o_, 'FLOT' + f].mean(), 2)])
R = pd.DataFrame(res, columns=['comparison', 'gar_gene', 'zebrafish', 'tissues', 'rmsd_to_gar_log2', 'times_best_when_one_tissue_dropped', 'brain_minus_others_log2', 'gar_brain_minus_others_log2'])
R.to_csv(f'{O}/gar_comparison_summary.tsv', sep='\t', index=False); print(R.to_string(index=False))
