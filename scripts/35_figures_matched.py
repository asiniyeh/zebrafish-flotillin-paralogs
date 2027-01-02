"""Figure 1 (trees and alternative exon) and Figure 5 (zebrafish copies against spotted gar). Run after 30, 31 and 33."""
import json, os
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, pandas as pd
from matplotlib.lines import Line2D
from Bio import Phylo
os.makedirs('figures', exist_ok=True)
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False, 'savefig.dpi': 640, 'savefig.bbox': 'tight'})
COL = dict(flot1a='#2a78d6', flot1b='#eb6834', flot2a='#1baf7a', flot2b='#eda100'); MRK = dict(flot1a='o', flot1b='s', flot2a='^', flot2b='D')   # as in 20_figures.py
it = lambda s: '$\\it{' + s.replace(' ', '\\ ') + '}$'
SP = dict(Drer='D. rerio', Olat='O. latipes', Trub='T. rubripes', Gacu='G. aculeatus', Onil='O. niloticus', Acal='A. calliptera', Pmar='P. mariae', Sfor='S. formosus (arowana)', Aang='A. anguilla (eel)', Locu='L. oculatus (gar)',
          Aoce='A. ocellicauda (bowfin)', Psen='P. senegalus (bichir)', Ecal='E. calabaricus (reedfish)', Arut='A. ruthenus (sterlet)', Lcha='L. chalumnae (coelacanth)', Xtro='X. tropicalis', Ggal='G. gallus', Hsap='H. sapiens', Mmus='M. musculus')
TEL = ['Drer', 'Olat', 'Trub', 'Gacu', 'Onil', 'Acal', 'Pmar', 'Sfor', 'Aang']
def letter(ax, l, x=-.02, y=1.): ax.text(x, y, l, transform=ax.transAxes, fontsize=11, fontweight='bold', ha='right', va='bottom')
# ---- Figure 1
LOBE = ('Lcha', 'Xtro', 'Ggal', 'Hsap', 'Mmus')          # root: ray-finned fishes against lobe-finned vertebrates
def supports(path):
    """Support of each branch as {split: label}, read before any re-rooting. In Newick the label belongs to the branch above
    a node, so re-rooting moves labels to the wrong branches; a split of the tips does not change."""
    t = Phylo.read(path, 'newick'); every = frozenset(c.name for c in t.get_terminals()); s = {}
    for c in t.get_nonterminals():
        k = frozenset(x.name for x in c.get_terminals()); s[k] = s[every - k] = c.name
    return s
def rooted(f):
    t = Phylo.read(f'out/matched/flot{f}_vertebrates.treefile', 'newick'); n = [c.name for c in t.get_terminals()]
    # rooting on a single ray-finned fish first lets the lobe-finned group be found whatever the stored orientation
    t.root_with_outgroup('Drer_flot' + f + 'a'); t.root_with_outgroup(t.common_ancestor([x for x in n if x[:4] in LOBE])); t.ladderize(); return t
fig = plt.figure(figsize=(7.1, 8.8)); gs = fig.add_gridspec(2, 2, height_ratios=[6.9, 1.6], hspace=.06, wspace=.04)
nodes = lambda f: [([f'{s}_flot{f}{g}' for s in TEL], o) for g, o in (('a', (-34, 8)), ('b', (-14, 14)))] + [([f'{s}_flot{f}{g}' for s in TEL for g in 'ab'], (-16, -18))]
for j, f in enumerate('12'):
    t = rooted(f); sup = supports(f'out/matched/flot{f}_vertebrates.treefile'); root = t.root; X = t.depths(); tips = root.get_terminals(); Y = {c: i for i, c in enumerate(tips)}
    def y(c):
        if c not in Y: Y[c] = sum(map(y, c.clades)) / len(c.clades)
        return Y[c]
    y(root); ax = fig.add_subplot(gs[0, j]); x = lambda c: X[c] - X[root]; w = max(map(x, tips)) + .26
    for c in root.find_clades():
        for k in c.clades: ax.plot([x(c), x(c), x(k)], [Y[c], Y[k], Y[k]], color='#444', lw=.8, solid_joinstyle='miter')
    for c in tips:
        n = SP[c.name[:4]].split(' ('); g = c.name[5:]; m = g in COL
        ax.text(x(c) + w * (.056 if m else .018), Y[c], it(n[0]) + (f' ({n[1]}' if len(n) > 1 else '') + (' ' + it('FLOT2') + '-like' if g == 'flot2like' else ''), va='center', fontsize=7)
        if m: ax.plot(x(c) + w * .024, Y[c], MRK[g], color=COL[g], ms=4)
    for ks, o in nodes(f):
        c = t.common_ancestor(ks)
        if {x.name for x in c.get_terminals()} != set(ks): print('not a group in the tree, no support shown:', ks[0][5:]); continue
        print('support', ks[0][5:] if len(ks) == 9 else 'teleost flot' + f, sup[frozenset(ks)])
        ax.annotate(sup[frozenset(ks)], (x(c), Y[c]), xytext=o, textcoords='offset points', fontsize=7, ha='right', arrowprops=dict(arrowstyle='-', lw=.5, color='#777'))
    ax.set_ylim(len(tips) + 1.6, -1); ax.set_xlim(-.05, w); ax.axis('off'); ax.set_title(it('FLOT' + f) + ' family', fontsize=9)
    ax.plot([0, .1], [len(tips) + .4] * 2, color='k', lw=1); ax.text(.115, len(tips) + .4, '0.1 substitutions per site', va='center', fontsize=7)
    ax.legend(handles=[Line2D([], [], marker=MRK[g], color=COL[g], ls='', ms=5, label=it(g)) for g in (f'flot{f}a', f'flot{f}b')], loc='lower left', bbox_to_anchor=(0, .09)); letter(ax, 'ab'[j])
b = fig.add_subplot(gs[1, :]); b.axis('off'); b.set_xlim(0, 1); b.set_ylim(6.8, -1.4); b.text(.2, -.9, 'Exon version 1'); b.text(.62, -.9, 'Exon version 2'); letter(b, 'c', y=.97)
iso = json.load(open('data/matched/isoforms.json')); V = ('ITLEIMTLQPKCEDVETAEGVAIT', 'LSLEIMTILCRCENIETSEGVPLD')
def window(n, v):
    s = {p[i:i + 24] for p in iso[n].values() for i in range(len(p) - 23)}; m = lambda w, q: sum(a == c for a, c in zip(w, V[q])); s = [w for w in s if m(w, v) >= 16 and m(w, v) > m(w, 1 - v)]
    return max(s, key=lambda w: m(w, v)) if s else None
for i, (n, l) in enumerate((('Hsap_flot2', 'Human ' + it('FLOT2')), ('Locu_flot2', 'Gar ' + it('FLOT2')), ('Psen_flot2', 'Bichir ' + it('FLOT2')), ('Drer_flot2a', 'Zebrafish ' + it('flot2a')), ('Aang_flot2a', 'Eel ' + it('flot2a')), ('Drer_flot2b', 'Zebrafish ' + it('flot2b')), ('Aang_flot2b', 'Eel ' + it('flot2b')))):
    b.text(0, i, l, va='center')
    for q, xx in ((0, .2), (1, .62)):
        w = window(n, q); b.text(xx, i, w or 'not found', va='center', fontsize=7, family='DejaVu Sans Mono' if w else 'DejaVu Sans', color='k' if w else '#A6400B')
[fig.savefig('figures/Fig1_phylogeny_alternative_exon.' + e) for e in ('png', 'pdf')]; plt.close(fig)
# ---- Figure 5
fig, axs = plt.subplots(2, 2, figsize=(7., 5.), sharey=True, layout='constrained', gridspec_kw=dict(width_ratios=[10, 8]))
for c, (f, ti) in enumerate((('phylofish', 'PhyloFish libraries'), ('multi_study', 'Independent studies'))):
    d = pd.read_csv(f'out/matched/gar_comparison_{f}.tsv', sep='\t', index_col=0); d = d.loc[['brain'] + sorted(set(d.index) - {'brain'})]; d = d - d.mean()
    for r, k in enumerate('12'):
        ax = axs[r, c]; a, bb = f'flot{k}a', f'flot{k}b'
        for q, col, m, ls, lw, l in (('FLOT' + k, 'k', 'o', '-', 2, 'gar ' + it('FLOT' + k)), (a, COL[a], '^', '--', 1.3, it(a)), (bb, COL[bb], 's', ':', 1.5, it(bb)), ('sum' + k, '#6B6B6B', 'D', '-', 1.2, it(a) + ' + ' + it(bb))):
            ax.plot(range(len(d)), d[q], color=col, marker=m, ls=ls, lw=lw, ms=4, label=l)
        ax.axhline(0, color='#ccc', lw=.6, zorder=0); ax.set_xticks(range(len(d)), d.index, rotation=45, ha='right'); ax.margins(x=.04, y=.06); letter(ax, 'abcd'[2 * r + c], -.03, 1.02)
        if not r: ax.set_title(ti, fontsize=9)
        if not c: ax.set_ylabel('Expression relative to\nown tissue mean (log$_2$)')
        else: ax.legend(loc='center left', bbox_to_anchor=(1.01, .5))
[fig.savefig('figures/Fig5_gar_comparison.' + e) for e in ('png', 'pdf')]; plt.close(fig)
