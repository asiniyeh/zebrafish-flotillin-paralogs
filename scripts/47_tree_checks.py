"""Vertebrate family trees of Figure 1a and Table S7b, and nucleotide trees of Table S8n (run after 31). Needs mafft and iqtree (v3).

Script 31 aligns the proteins in the order in which script 30 fetched them. The trees of Table S7b, and the FLOT1 tree of Figure 1a,
were fitted again with the proteins in the order of Table S6a (species name, then gene). MAFFT then places a few residues of the
variable C-terminal tail of FLOT1 differently (residues 420-434 of zebrafish Flot1a), and this alone decides whether flot1a forms
a group. The last part therefore repeats the trees on the columns without gaps.
Outputs in out/matched: early_branches.tsv, tree_tests.tsv, nucleotide_flot2_trees.tsv, flot1_vertebrates.treefile (Figure 1a)."""
import json, os, re, shutil, subprocess
from concurrent.futures import ThreadPoolExecutor
O = 'out/matched'; W = f'{O}/work47'; os.makedirs(W, exist_ok=True); IQ = shutil.which('iqtree3') or shutil.which('iqtree')
P = {k: v[1] for k, v in json.load(open('data/matched/proteins.json')).items()}; CDS = json.load(open('data/matched/cds.json'))
TEL = ['Drer', 'Olat', 'Trub', 'Gacu', 'Onil', 'Acal', 'Pmar', 'Sfor', 'Aang']; MODEL = {'flot1': 'Q.PLANT+I+G4', 'flot2': 'Q.PLANT+I+R3'}   # chosen by ModelFinder (BIC)
# species codes in the alphabetical order of the full species names
ORDER = ['Arut', 'Aoce', 'Aang', 'Acal', 'Drer', 'Ecal', 'Ggal', 'Gacu', 'Hsap', 'Lcha', 'Locu', 'Mmus', 'Onil', 'Olat', 'Pmar', 'Psen', 'Sfor', 'Trub', 'Xtro']
def fasta(s): return {x.split('\n', 1)[0].split()[0]: x.split('\n', 1)[1].replace('\n', '') for x in s.split('>')[1:]}
def write(name, d):
    with open(name, 'w', newline='\n') as f: f.write(''.join(f'>{k}\n{v}\n' for k, v in d.items()))
    return name
def iq(aln, model, prefix, *a):
    subprocess.run([IQ, '-s', aln, '-m', model, *a, '-T', '1', '--redo', '-quiet', '--prefix', prefix], check=True, capture_output=True, stdin=subprocess.DEVNULL); return prefix
text = lambda p: open(p).read(); lnl = lambda p: float(re.search(r'Log-likelihood of the tree: (-[\d.]+)', text(p + '.iqtree')).group(1)); best = lambda p: re.search(r'according to BIC: (\S+)', text(p + '.iqtree')).group(1)
SUP = '-B', '1000', '-alrt', '1000', '--seed'
def splits(p):
    """{set of tips on one side of a branch: (support, length)}"""
    t = re.findall(r'[(),;]|[^(),;]+', text(p + '.treefile').strip()); st, out = [[]], []
    for i, c in enumerate(t):
        if c == '(': st.append([])
        elif c == ')': s = frozenset().union(*st.pop()); st[-1].append(s); out.append([s, '', 0.])
        elif c not in ',;':
            n, _, l = c.partition(':')
            if t[i - 1] == ')': out[-1][1:] = [n, float(l or 0)]
            else: st[-1].append(frozenset([n])); out.append([st[-1][-1], '', float(l or 0)])
    al = frozenset().union(*[o[0] for o in out]); return {s: (n, l) for q, n, l in out for s in (q, al - q)}
def au(aln, model, a, b, prefix):
    """Approximately unbiased test of tree b against tree a: log-likelihood difference and P."""
    with open(prefix + '.input', 'w') as f: f.write(text(a + '.treefile') + text(b + '.treefile'))
    iq(aln, model, prefix, '-z', prefix + '.input', '-zb', '10000', '-au', '-n', '0', '--seed', '1'); x = text(prefix + '.iqtree'); x = x[x.find('USER TREES'):]
    r = [l.split() for l in re.findall(r'^\s+\d\s+-\d.*$', x, re.M)]; return round(float(r[1][2]), 2), r[1][-2]
def nwk(*g): return '(' + ','.join(x if isinstance(x, str) else nwk(*x) for x in g) + ')'
def constrained(aln, model, tree, prefix):
    with open(prefix + '.constraint', 'w') as f: f.write(nwk(*tree) + ';\n')
    return iq(aln, model, prefix, '-g', prefix + '.constraint', '--seed', '1')
pool = ThreadPoolExecutor(3)                                     # three single-thread searches at a time
grp = lambda f, c, drop=(): [f'{s}_{f}{x}' for x in c for s in TEL if f'{s}_{f}{x}' not in drop]
rows, tests, A = [], [], {}
for f in MODEL:
    key = lambda k: (ORDER.index(k[:4]), k[5:] != 'flot2like', k[5:])
    k = sorted((x for x in P if f in x and x[:4] in ORDER), key=key); src = write(f'{W}/{f}.faa', {x: P[x] for x in k})
    A[f] = fasta(subprocess.run(['mafft', '--localpair', '--maxiterate', '1000', '--quiet', src], check=True, capture_output=True, text=True, stdin=subprocess.DEVNULL).stdout); aln = write(f'{W}/{f}.aln', A[f])
    a, b = grp(f, 'a'), grp(f, 'b'); rest = [x for x in k if x not in a + b]; t = list(pool.map(lambda s: iq(aln, MODEL[f], f'{W}/{f}_{s}', *SUP, s), '123')); S = [splits(p) for p in t]
    con = constrained(aln, MODEL[f], [[a, b], *rest], f'{W}/{f}_groups'); C = splits(con)
    full = [i for i in range(len(A[f][k[0]])) if all(A[f][x][i] != '-' for x in k)]; g = splits(iq(write(f'{W}/{f}_nogap.aln', {x: ''.join(A[f][x][i] for i in full) for x in k}), 'MFP', f'{W}/{f}_nogap', *SUP, '1'))
    L = {f'{f}a': a, f'{f}b': b, f'all teleost {f}': a + b}
    if f == 'flot2': L |= {'after eel flot2b': grp(f, 'ab', ['Aang_flot2b']), 'after arowana flot2b': grp(f, 'ab', ['Aang_flot2b', 'Sfor_flot2b']), 'after zebrafish and eel flot2a': grp(f, 'ab', ['Aang_flot2b', 'Sfor_flot2b', 'Drer_flot2a', 'Aang_flot2a']), 'arowana flot2a with the remaining flot2b': ['Sfor_flot2a', *grp(f, 'b', ['Aang_flot2b', 'Sfor_flot2b'])]}
    for n, tips in L.items():
        q = frozenset(tips)
        if n in (f + 'a', f + 'b'): rows.append([f, 'a and b groups imposed', n, f'{C[q][1]:.4f}', round(C[q][1] * 428, 1), ''])
        for lab, X in (('three searches', S), (f'{len(full)} columns without gaps', [g])):
            if all(q in s for s in X): rows.append([f, lab, n, f'{X[0][q][1]:.4f}', round(X[0][q][1] * 428, 1), '; '.join(s[q][0] for s in X)])
            else: rows.append([f, lab, n, 'not a group', '', ''])
    def diff(x, y): v = [(p, q) for p, q in zip(A[f][x], A[f][y]) if '-' not in (p, q)]; return sum(p != q for p, q in v) / len(v)
    rows.append([f, 'all teleost pairs', 'mean a-b difference, % of residues', round(100 * sum(diff(x, y) for x in a for y in b) / (len(a) * len(b)), 1), '', ''])
    if f == 'flot1':
        shutil.copy(t[0] + '.treefile', f'{O}/flot1_vertebrates.treefile'); r = ['Sfor_flot1a']
        tests.append(['FLOT1 proteins', 'arowana flot1a outside all other teleost flot1', *au(aln, MODEL[f], t[0], constrained(aln, MODEL[f], [[[grp(f, 'a', r), b], r[0]], *rest], f'{W}/{f}_arowana'), f'{W}/{f}_au')])
# tree of all 63 proteins (alignment of script 31) on the columns without gaps
Z = fasta(text(f'{O}/work/full.aln')); full = [i for i, c in enumerate(zip(*Z.values())) if '-' not in c]; z = splits(iq(write(f'{W}/all63_nogap.aln', {x: ''.join(s[i] for i in full) for x, s in Z.items()}), 'Q.INSECT+R5', f'{W}/all63_nogap', *SUP, '1'))
for f in MODEL:
    for n, tips in ((f + 'a', grp(f, 'a')), (f + 'b', grp(f, 'b')), ('all teleost ' + f, grp(f, 'ab'))):
        q = frozenset(tips); rows.append([f, f'all 63 proteins, {len(full)} columns without gaps', n, *((f'{z[q][1]:.4f}', round(z[q][1] * 428, 1), z[q][0]) if q in z else ('not a group', '', ''))])
# nucleotide trees of flot2: complete codons of 28 genes (without mouse and the frog FLOT2-like gene)
k = [x for x in A['flot2'] if x not in ('Xtro_flot2like', 'Mmus_flot2')]; full = [i for i in range(len(A['flot2'][k[0]])) if all(A['flot2'][x][i] != '-' for x in k)]; cod = {}
for x in k:
    s = A['flot2'][x]; n = [s[:i].count('-') for i in full]; cod[x] = [CDS[x][3 * (i - g):3 * (i - g) + 3] for i, g in zip(full, n)]
p12 = write(f'{W}/flot2_12.fa', {x: ''.join(c[:2] for c in v) for x, v in cod.items()}); p123 = write(f'{W}/flot2_codon.fa', {x: ''.join(v) for x, v in cod.items()})
a, b = grp('flot2', 'a'), grp('flot2', 'b'); G = {'all teleost flot2': a + b, 'flot2a': a, 'flot2b': b, 'flot2b without eel and arowana': grp('flot2', 'b', ['Aang_flot2b', 'Sfor_flot2b'])}
def line(data, seed, model, p): S = splits(p); return [data, model, seed, len(full), round(lnl(p), 1), *[S[frozenset(t)][0] if frozenset(t) in S else 'not recovered' for t in G.values()]]
J = pool.submit(iq, p123, 'GY+F3X4+R3', f'{W}/codon_1', '-st', 'CODON', *SUP, '1')
N = list(pool.map(lambda s: iq(p12, 'MFP', f'{W}/nt_{s}', *SUP, s), '123')); nt = [line('codon positions 1 and 2', s, best(p), p) for s, p in zip('123', N)]; top = max(N, key=lnl); m = best(top)   # model chosen in each search
c = constrained(p12, m, [a, b, *[x for x in k if x not in a + b]], f'{W}/nt_groups'); tests.append(['flot2, codon positions 1 and 2', 'a and b groups imposed', *au(p12, m, top, c, f'{W}/nt_au')])
nt.append(line('codon model', '1', 'GY+F3X4+R3', J.result()))
for n, h, R in (('early_branches', ['family', 'tree', 'branch', 'length', 'changes_over_428_residues', 'SH-aLRT/UFBoot'], rows), ('tree_tests', ['data', 'alternative tree', 'delta_lnL', 'p_AU'], tests), ('nucleotide_flot2_trees', ['data', 'model', 'search', 'codons', 'lnL', *G], nt)):
    with open(f'{O}/{n}.tsv', 'w') as f: f.writelines('\t'.join(map(str, r)) + '\n' for r in [h] + R)
    print(n); [print('  ', *r, sep=' | ') for r in R]
