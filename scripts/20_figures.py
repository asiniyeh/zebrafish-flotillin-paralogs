"""Figures for Manuscript 2 (zebrafish flotillin paralogs).
Categorical colours = reference palette slots 1-4 (validated: CVD/normal-vision pass; contrast WARN -> every
gene is also identified by marker shape and direct label). Sequential = single blue ramp."""
import csv, re, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from Bio import Phylo

R = '.'; O = f'{R}/out'; F = f'{R}/figures'
import os; os.makedirs(F, exist_ok=True)
G = ['flot1a', 'flot1b', 'flot2a', 'flot2b']
COL = dict(zip(G, ['#2a78d6', '#eb6834', '#1baf7a', '#eda100']))
MRK = dict(zip(G, ['o', 's', '^', 'D']))
INK, INK2, GRID = '#0b0b0b', '#52514e', '#e4e3df'
BLUE = LinearSegmentedColormap.from_list('seq', ['#f4f8fd', '#cde2fb', '#86b6ef', '#3987e5', '#1c5cab', '#0d366b'])
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8, 'axes.edgecolor': INK2, 'axes.labelcolor': INK,
                     'xtick.color': INK2, 'ytick.color': INK2, 'axes.spines.top': False, 'axes.spines.right': False,
                     'savefig.dpi': 300, 'savefig.bbox': 'tight', 'figure.facecolor': 'white'})
def it(s): return f'$\\it{{{s}}}$'
def save(fig, name):
    fig.savefig(f'{F}/{name}.png'); fig.savefig(f'{F}/{name}.pdf'); plt.close(fig)

# ---------- Figure 1: phylogeny + exon structure ----------
SP = {'Dmel': 'D. melanogaster', 'Bflo': 'B. floridae', 'Hsap': 'H. sapiens', 'Mmus': 'M. musculus', 'Ggal': 'G. gallus',
      'Xtro': 'X. tropicalis', 'Lcha': 'L. chalumnae', 'Locu': 'L. oculatus (gar)', 'Drer': 'D. rerio', 'Olat': 'O. latipes',
      'Gacu': 'G. aculeatus', 'Trub': 'T. rubripes', 'Onil': 'O. niloticus', 'Acal': 'A. calliptera', 'Pmar': 'P. mariae',
      'Sfor': 'S. formosus (arowana)', 'Aang': 'A. anguilla (eel)', 'Psen': 'P. senegalus (bichir)', 'Ecal': 'E. calabaricus (reedfish)', 'Arut': 'A. ruthenus (sterlet)'}
ORTH = {'flot1a': ['Drer_flot1a', 'Onil_flot1a', 'Acal_flot1a', 'Pmar_flot1a', 'Olat_flot1a', 'Gacu_LOC120826874', 'Trub_LOC100049641', 'Sfor_LOC108926584', 'Aang_flot1a'],
        'flot1b': ['Drer_flot1b', 'Onil_flot1b', 'Acal_flot1b', 'Pmar_flot1b', 'Olat_flot1b', 'Gacu_flot1b', 'Trub_flot1b', 'Sfor_flot1b', 'Aang_flot1b'],
        'flot2a': ['Drer_flot2a', 'Onil_LOC100700865', 'Acal_LOC113030224', 'Pmar_LOC134637856', 'Olat_LOC101169802', 'Gacu_LOC120822621', 'Trub_LOC100049642', 'Sfor_LOC108936250', 'Aang_LOC118234910'],
        'flot2b': ['Drer_flot2b', 'Onil_LOC100710678', 'Acal_LOC113036415', 'Pmar_LOC134640936', 'Olat_LOC101164911', 'Gacu_LOC120816123', 'Trub_LOC100049643', 'Sfor_LOC108938262', 'Aang_LOC118209272']}
def tip_group(n):
    for g, ps in ORTH.items():
        if any(n.startswith(p + '_') for p in ps): return g
    return None
def tip_label(n):
    ab, rest = n.split('_', 1)
    gene = re.sub(r'_(XP|NP)_\d+_\d+$', '', rest)
    grp = tip_group(n)
    return f'{SP[ab]}  {grp if grp else gene}'
t = Phylo.read(f'{O}/phylo2/ext_ml.treefile', 'newick')
t.root_with_outgroup([c for c in t.get_terminals() if c.name.startswith('Dmel')])
t.ladderize()
key = set()
for g, ps in ORTH.items():
    key.add(id(t.common_ancestor([c for c in t.get_terminals() if tip_group(c.name) == g])))
for f in (('flot1a', 'flot1b'), ('flot2a', 'flot2b')):
    key.add(id(t.common_ancestor([c for c in t.get_terminals() if tip_group(c.name) in f])))
for c in t.get_nonterminals():
    if c.name and '/' in c.name:
        a, b = c.name.split('/')
        c.name = None; c.confidence = None
        c.comment = f'{float(a):.0f}/{float(b):.0f}' if (id(c) in key or len(c.get_terminals()) >= 20) else None
fig = plt.figure(figsize=(7.2, 9.0))
ax = fig.add_axes([0.02, 0.25, 0.96, 0.73])
labs = {c.name: tip_label(c.name) for c in t.get_terminals()}
def lc(c):
    return COL.get(tip_group(c.name), INK) if c.is_terminal() else INK
Phylo.draw(t, axes=ax, do_show=False, label_func=lambda c: labs.get(c.name, ''), label_colors=lambda s: INK)
_dep = t.depths(); _yp = {}
for _i, _c in enumerate(t.get_terminals()): _yp[id(_c)] = _i + 1
def _y(c):
    if id(c) not in _yp: _yp[id(c)] = (_y(c.clades[0]) + _y(c.clades[-1])) / 2
    return _yp[id(c)]
for _c in t.get_nonterminals():
    if _c.comment:
        ax.text(_dep[_c] - 0.005, _y(_c) - 0.35, _c.comment, ha='right', va='bottom', fontsize=5.2, color=INK2,
                bbox=dict(boxstyle='square,pad=0.05', fc='white', ec='none'), zorder=5)
for txt in ax.texts:
    txt.set_fontsize(5.0)
    lab = txt.get_text().strip()
    for g in G:
        if lab.endswith(g): txt.set_color(INK); txt.set_fontweight('bold' if lab.startswith('D. rerio') else 'normal')
for g in G:  # colour markers at tips of each teleost orthology group
    pass
ax.set_axis_off()
ax.set_title('A   Maximum-likelihood phylogeny of flotillins, 61 proteins from 20 species (LG+R4; SH-aLRT/UFBoot shown for paralog-group and major nodes)',
             loc='left', fontsize=8, color=INK)
# coloured group bars
ys = {c.name: i + 1 for i, c in enumerate(t.get_terminals())}
xmax = max(t.depths().values())
for g in G:
    yy = [ys[c.name] for c in t.get_terminals() if tip_group(c.name) == g]
    ax.plot([xmax * 1.53] * 2, [min(yy) - .3, max(yy) + .3], color=COL[g], lw=3, solid_capstyle='round')
    ax.text(xmax * 1.56, np.mean(yy), it(g), va='center', fontsize=7.5, color=INK)
ax.set_xlim(0, xmax * 1.72)
# exon structure
ex = {}
for r in csv.DictReader(open(f'{O}/flot_ref_exons.tsv'), delimiter='\t'):
    if r['species'] == 'Danio_rerio' and r['gene'] in G: ex['zebrafish ' + r['gene']] = (r['gene'], list(map(int, r['exon_lengths_nt'].split(','))))
    if r['species'] == 'Homo_sapiens': ex['human ' + r['gene']] = (None, list(map(int, r['exon_lengths_nt'].split(','))))
order = ['human FLOT1', 'zebrafish flot1a', 'zebrafish flot1b', 'human FLOT2', 'zebrafish flot2a', 'zebrafish flot2b']
ax2 = fig.add_axes([0.10, 0.03, 0.86, 0.18])
for i, k in enumerate(order):
    g, L = ex[k]; x = 0; y = len(order) - i
    for j, l in enumerate(L):
        ax2.add_patch(plt.Rectangle((x, y - .3), l, .6, facecolor=COL[g] if g else '#9a9893', edgecolor='white', lw=1.2))
        x += l + 12
    ax2.text(-20, y, (k.split()[0] + ' ' + it(k.split()[1])) if g else k, ha='right', va='center', fontsize=7)
    ax2.text(x + 10, y, f'{len(L)} coding exons', va='center', fontsize=6.5, color=INK2)
ax2.set_xlim(-10, 1700); ax2.set_ylim(.3, len(order) + .7); ax2.set_yticks([])
ax2.spines['left'].set_visible(False); ax2.set_xlabel('coding sequence (nt; exons drawn to scale, introns not to scale)')
ax2.set_title('B   Coding-exon structure', loc='left', fontsize=8, color=INK, x=-0.08)
save(fig, 'Fig1_phylogeny_exons')

# ---------- Figure 2: adult tissues ----------
import gzip, glob
ids = {l.split()[1]: l.split()[0] for l in open(f'{R}/data/expr/flot_ids.tsv')}
tab = {}
for f in sorted(glob.glob(f'{R}/data/expr/adult/*.gz')):
    tis = re.search(r'seq-([A-Za-z]+)_', f).group(1)
    for l in gzip.open(f, 'rt'):
        p = l.split('\t')
        if p[0] in ids: tab.setdefault(ids[p[0]], {})[tis] = float(p[2])
A = pd.DataFrame(tab).T.loc[G]
A.to_csv(f'{O}/expr/adult_tpm_flot.tsv', sep='\t')
logA = np.log2(A + 1)
tau = (1 - logA.div(logA.max(axis=1), axis=0)).sum(axis=1) / (logA.shape[1] - 1)
tau.to_csv(f'{O}/expr/adult_tau.tsv', sep='\t', header=['tau'])
tis_order = ['Brain', 'Testis', 'Heart', 'Spleen', 'Kidney', 'Skin', 'Muscle', 'Colon', 'Intestine', 'Liver']
fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.2, 2.4), gridspec_kw={'width_ratios': [4.2, 1.6], 'wspace': 0.55})
M = logA[tis_order]
im = a1.imshow(M.values, cmap=BLUE, aspect='auto', vmin=0, vmax=M.values.max())
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        v = A.loc[G[i], tis_order[j]]
        a1.text(j, i, f'{v:.0f}' if v >= 10 else f'{v:.1f}', ha='center', va='center', fontsize=6,
                color='white' if M.values[i, j] > 4.2 else INK)
a1.set_xticks(range(len(tis_order))); a1.set_xticklabels(tis_order, rotation=40, ha='right')
a1.set_yticks(range(4)); a1.set_yticklabels([it(g) for g in G])
for s in a1.spines.values(): s.set_visible(False)
a1.tick_params(length=0)
cb = fig.colorbar(im, ax=a1, fraction=0.04, pad=0.02); cb.set_label('log$_2$(TPM + 1)', fontsize=7); cb.outline.set_visible(False)
a1.set_title('A   Adult tissue expression (TPM shown in cells)', loc='left', fontsize=8)
for i, g in enumerate(G):
    a2.barh(i, tau[g], color=COL[g], height=0.6)
    a2.text(tau[g] + 0.01, i, f'{tau[g]:.2f}', va='center', fontsize=6.5)
a2.set_yticks(range(4)); a2.set_yticklabels([it(g) for g in G]); a2.invert_yaxis()
a2.set_xlim(0, 1); a2.set_xlabel('tissue-specificity index τ'); a2.grid(axis='x', color=GRID, lw=0.6); a2.set_axisbelow(True)
a2.set_title('B   Specificity', loc='left', fontsize=8)
save(fig, 'Fig2_adult_tissues')

# ---------- Figure 3: Daniocell ----------
tis = pd.read_csv(f'{O}/expr/daniocell_by_tissue.tsv', sep='\t', header=[0, 1], index_col=0)
mean = tis['mean_cp10k'][G]
share = pd.read_csv(f'{O}/expr/daniocell_paralog_share_by_tissue.tsv', sep='\t', index_col=0)
order = share.sort_values('flot1a_share_of_flot1', ascending=False).index
stg = pd.read_csv(f'{O}/expr/daniocell_by_stagegroup.tsv', sep='\t', header=[0, 1], index_col=0)['mean_cp10k'][G]
stg.index = [s.strip() for s in stg.index]
mid = [np.mean(list(map(float, s.split('-')))) for s in stg.index]
fig = plt.figure(figsize=(7.2, 5.2))
a1 = fig.add_axes([0.13, 0.12, 0.32, 0.80])
Mz = mean.loc[order]; Mz = Mz / Mz.max()
im = a1.imshow(Mz.values, cmap=BLUE, aspect='auto', vmin=0, vmax=1)
a1.set_yticks(range(len(order))); a1.set_yticklabels(order, fontsize=6.5)
a1.set_xticks(range(4)); a1.set_xticklabels([it(g) for g in G], rotation=0, fontsize=7)
a1.xaxis.tick_top(); a1.tick_params(length=0)
for s in a1.spines.values(): s.set_visible(False)
cb = fig.colorbar(im, ax=a1, fraction=0.05, pad=0.03, location='bottom'); cb.set_label('mean expression, scaled to each gene\'s maximum', fontsize=7); cb.outline.set_visible(False)
a1.set_title('A   Expression by tissue (Daniocell, 3–120 hpf)', loc='left', fontsize=8, x=-0.35, y=1.06)
a2 = fig.add_axes([0.60, 0.58, 0.37, 0.34])
y = np.arange(len(order))
a2.barh(y - 0.2, share.loc[order, 'flot1a_share_of_flot1'], height=0.38, color=COL['flot1a'], label=it('flot1a') + ' share of ' + it('flot1'))
a2.barh(y + 0.2, 1 - share.loc[order, 'flot2a_share_of_flot2'], height=0.38, color=COL['flot2b'], label=it('flot2b') + ' share of ' + it('flot2'))
a2.set_yticks(y); a2.set_yticklabels(order, fontsize=5.5); a2.invert_yaxis(); a2.set_xlim(0, 0.6)
a2.set_xlabel('fraction of paralog-pair signal', fontsize=7); a2.grid(axis='x', color=GRID, lw=0.6); a2.set_axisbelow(True)
bs = pd.read_csv(f'{O}/expr/daniocell_share_bootstrap.tsv', sep='\t', index_col=0).loc[order]
a2.errorbar(bs['flot1a_share'], y - 0.2, xerr=[bs['flot1a_share'] - bs['flot1a_lo'], bs['flot1a_hi'] - bs['flot1a_share']], fmt='none', ecolor=INK2, elinewidth=0.6, capsize=1.2)
a2.errorbar(bs['flot2b_share'], y + 0.2, xerr=[bs['flot2b_share'] - bs['flot2b_lo'], bs['flot2b_hi'] - bs['flot2b_share']], fmt='none', ecolor=INK2, elinewidth=0.6, capsize=1.2)
a2.legend(fontsize=6, frameon=True, framealpha=0.9, edgecolor='none', loc='center right')
a2.set_title('B   Paralog share (95% bootstrap CI)', loc='left', fontsize=8)
a3 = fig.add_axes([0.60, 0.10, 0.37, 0.34])
for g in G:
    a3.plot(mid, stg[g], color=COL[g], lw=2, marker=MRK[g], ms=4, markeredgecolor='white', markeredgewidth=0.6)
    off = {'flot1b': 0.07, 'flot2b': -0.07}.get(g, 0)
    a3.text(mid[-1] + 3, stg[g].iloc[-1] + off, it(g), va='center', fontsize=7)
a3.set_xlabel('stage (hours post-fertilisation)'); a3.set_ylabel('mean CP10K'); a3.grid(axis='y', color=GRID, lw=0.6)
a3.set_xlim(0, 135); a3.set_title('C   Developmental time course', loc='left', fontsize=8)
save(fig, 'Fig3_daniocell')

# ---------- Figure 4: optic nerve crush RGCs ----------
nc = pd.read_csv(f'{O}/expr/onc_rgc_flot_normcounts_raw_batch.tsv', sep='\t')
de = pd.read_csv(f'{O}/expr/onc_rgc_flot_DE_raw_batch.tsv', sep='\t')
tps = ['naive', '1dpi', '3dpi', '6dpi', '10dpi', '14dpi']; xs = [0, 1, 2, 3, 4, 5]
fig, axs = plt.subplots(1, 5, figsize=(7.2, 2.1), sharex=True)
rng = np.random.default_rng(1)
for ax, g in zip(axs, G + ['tuba1a']):
    c = COL.get(g, '#6b6a66'); m = MRK.get(g, 'o')
    d = nc[nc.gene == g]
    base = d[d.tp == 'naive'].norm_count.mean()
    means = []; stars = []
    for tp, x in zip(tps, xs):
        v = d[d.tp == tp].norm_count / base
        ax.scatter(x + rng.uniform(-0.18, 0.18, len(v)), v, s=8, color=c, marker=m, alpha=0.55, linewidths=0)
        means.append(v.mean())
        if tp != 'naive':
            p = de[(de.gene == g) & (de.timepoint == tp)].padj.values[0]
            star = '***' if p < 0.001 else '**' if p < 0.01 else '*' if p < 0.05 else ''
            if star: stars.append((x, v.max(), star))
    ax.plot(xs, means, color=c, lw=2)
    top = d.norm_count.max() / base; ax.set_ylim(top=top * 1.22)
    for x, vm, st in stars: ax.text(x, vm + top * 0.05, st, ha='center', fontsize=7, color=INK)
    ax.axhline(1, color=GRID, lw=0.8, zorder=0)
    ax.set_title(it(g) + (' (control)' if g == 'tuba1a' else ''), fontsize=8)
    ax.set_xticks(xs); ax.set_xticklabels(['0', '1', '3', '6', '10', '14'], fontsize=6.5); ax.set_xlim(-0.5, 5.5)
axs[0].set_ylabel('expression relative\nto uninjured RGCs')
fig.supxlabel('days after optic nerve crush (0 = uninjured)', fontsize=8, y=-0.02)
fig.suptitle('Flotillin paralogs in FACS-purified retinal ganglion cells after optic nerve crush (GSE289140)', fontsize=8, x=0.02, ha='left', y=1.04)
fig.tight_layout(w_pad=0.6)
save(fig, 'Fig4_onc_rgc')
print('tau', tau.round(2).to_dict())
