"""Figure S2 (further analyses). Run after 33 and 38. Besides their outputs it reads three published supplementary tables
saved as text in tables/ (S8a exon version use, S8d neural clusters, S8f other teleosts) and the Daniocell cell metadata
(data/expr/daniocell/metadata.tsv.gz, from 00_download.sh) for the total UMI count of each cluster. Output: figures/FigS2_further_analyses"""
import os
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
os.makedirs('figures', exist_ok=True)
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False})
A, B, GREY = '#2a78d6', '#eb6834', '#bdbdbd'; it = lambda s: '$\\it{' + s.replace(' ', '\\ ') + '}$'; tab = lambda n: pd.read_csv(f'tables/{n}.tsv', sep='\t')
fig = plt.figure(figsize=(7.2, 6.6)); W, H = .341, .357
ax = {k: fig.add_axes([x, y, W, H]) for k, x, y in (('a', .135, .5642), ('b', .6302, .5642), ('c', .135, .0751), ('d', .6302, .0751))}
for k, a in ax.items(): fig.text(a.get_position().x0 - .0816, .94 if k in 'ab' else .451, k, fontsize=11, fontweight='bold')
# a: neural, eye and glial clusters with at least 30 flot1 UMIs
d = tab('S8d'); M = pd.read_csv('data/expr/daniocell/metadata.tsv.gz', sep='\t', usecols=['nUMI', 'clust']); d['total'] = d.cluster.map(M.groupby('clust').nUMI.sum())
d = d[d.flot1a_UMIs + d.flot1b_UMIs >= 30]; a = ax['a']
for c, l, col in (('proliferating progenitor', 'proliferating progenitors', B), ('intermediate', 'intermediate or glial', GREY), ('post-mitotic neuron', 'post-mitotic neurons', A)):
    q = d[d['class'] == c]; a.scatter(q.flot1b_UMIs / q.total * 1e4, q.flot1a_UMIs / q.total * 1e4, s=np.sqrt(q.cells) / 2, color=col, alpha=.8, edgecolors='white', linewidths=.3, label=f'{l} ({len(q)})')
lim = 2.5e-3, 4; a.plot(lim, lim, color='#888', lw=.7, ls='--', zorder=0); a.set(xscale='log', yscale='log', xlim=lim, ylim=lim, xlabel=it('flot1b') + ' (counts per 10,000 UMI)', ylabel=it('flot1a') + ' (counts per 10,000 UMI)')
h = a.legend(loc='lower left', bbox_to_anchor=(0, 1), fontsize=6.5, handletextpad=.3, borderpad=.2, labelspacing=.25).legend_handles
for x in h: x.set_sizes([22])
# b: flot1a share by tissue, median over libraries
o = tab('S8f'); z = pd.read_csv('out/matched/zebrafish_libraries.tsv', sep='\t'); z['species'] = 'Danio rerio'; T = pd.concat([z, o]); T['share'] = T.flot1a / (T.flot1a + T.flot1b); m = T.groupby(['species', 'tissue']).share.median(); a = ax['b']
SP = (('Danio rerio', 'zebrafish'), ('Oryzias latipes', 'medaka'), ('Astatotilapia calliptera', it('A. calliptera')), ('Gasterosteus aculeatus', 'stickleback'), ('Takifugu rubripes', 'fugu'), ('Anguilla anguilla', 'eel'))
for i, (s, _) in enumerate(SP):
    v = m[s].dropna(); r = v.drop(['brain', 'eye'], errors='ignore'); a.scatter(r, [i] * len(r), s=14, color='#888', alpha=.6, lw=0, label=None if i else 'other tissues')
    if 'brain' in v: a.scatter(v['brain'], i, s=60, color=A, lw=0, zorder=3, label=None if i else 'brain')
    if 'eye' in v: a.scatter(v['eye'], i, s=36, facecolor='white', edgecolor=A, lw=1.3, zorder=4, label=None if i else 'eye')
a.set(xlim=(-.03, 1), ylim=(5.25, -.25), xlabel=it('flot1a') + ' share of ' + it('flot1') + ' (median per tissue)'); a.set_yticks(range(6), [l for _, l in SP]); a.legend(loc='lower right', fontsize=6.5)
# c: flot2a reads with exon version 2
e = tab('S8a'); e['n'] = e.flot2a_version1 + e.flot2a_version2; e = e[e.n >= 20].reset_index(drop=True); a = ax['c']; C = {'Adult tissue': '#0f7a54', 'RGC': '#1baf7a', 'Embryo': '#8fd9b8'}; pre = {'Adult tissue': '', 'RGC': 'RGC, ', 'Embryo': 'embryo, '}
for r in e.itertuples():
    a.plot([r.ci_low, r.ci_high], [r.Index] * 2, color=C[r.group], lw=1.2, solid_capstyle='butt'); a.scatter(r.version2_fraction, r.Index, s=28, color=C[r.group], lw=0, zorder=3); a.text(1.01, r.Index, r.n, transform=a.get_yaxis_transform(), va='center', fontsize=6, color='#555')
a.text(1.01, -1.35, 'reads', transform=a.get_yaxis_transform(), va='center', fontsize=6, color='#555'); a.set(xlim=(0, .8), ylim=(len(e) - .05, -.95), xlabel=it('flot2a') + ' reads with exon version 2 (fraction)'); a.set_yticks(range(len(e)), [pre[g] + t for g, t in zip(e.group, e.tissue_or_stage)], fontsize=7)
# d: H3K4me3 at the flot1 promoters
p = pd.read_csv('out/expr/histone_peaks.tsv', sep='\t').pivot_table(index='tissue', columns=['mark', 'gene'], values='promoter_peak_fold'); a = ax['d']
for g, col, s in (('flot1a', A, -.2), ('flot1b', B, .2)):
    v = p['H3K4me3', g].values; a.barh(np.arange(len(v)) + s, v, height=.36, color=col, label=it(g))
    for i in np.flatnonzero(p['H3K27ac', g].values > 0): a.text(v[i] + .8, i + s, 'ac', va='center', fontsize=6, color=col)
a.set(xlim=(0, 56), ylim=(9.87, -.86), xlabel='H3K4me3 at promoter (fold enrichment)'); a.set_yticks(range(len(p)), [t.lower() for t in p.index]); a.legend(loc='lower left', bbox_to_anchor=(-.02, 1), ncols=2, fontsize=6.5); a.text(1, 1.03, 'ac, H3K27ac peak', transform=a.transAxes, ha='right', fontsize=6, color='#555')
fig.savefig('figures/FigS2_further_analyses.pdf'); fig.savefig('figures/FigS2_further_analyses.png', dpi=600)