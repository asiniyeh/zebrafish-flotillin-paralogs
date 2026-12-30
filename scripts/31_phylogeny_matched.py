"""Phylogeny, topology tests and relative-rate tests on matched isoforms (run after 30).
Needs mafft and iqtree (v3) on the PATH. Outputs in out/matched/."""
import io, json, os, re, shutil, subprocess
from Bio import SeqIO
from scipy.stats import chi2, false_discovery_control
O = 'out/matched'; W = f'{O}/work'; os.makedirs(W, exist_ok=True)
IQ = shutil.which('iqtree3') or shutil.which('iqtree')
P = {k: v[1] for k, v in json.load(open('data/matched/proteins.json')).items()}; CDS = json.load(open('data/matched/cds.json'))
TEL = ['Drer', 'Olat', 'Trub', 'Gacu', 'Onil', 'Acal', 'Pmar', 'Sfor', 'Aang']
def run(c, **k): return subprocess.run(c, capture_output=True, text=True, stdin=subprocess.DEVNULL, check=True, **k)
def align(ks, out):
    open(out + '.faa', 'w').write(''.join(f'>{k}\n{P[k]}\n' for k in ks))
    s = run(['mafft', '--localpair', '--maxiterate', '1000', '--quiet', out + '.faa']).stdout
    open(out + '.aln', 'w').write(s); return {r.id: str(r.seq) for r in SeqIO.parse(io.StringIO(s), 'fasta')}
def tsv(name, head, rows):
    with open(f'{O}/{name}.tsv', 'w') as f:
        f.write('\t'.join(head) + '\n'); [f.write('\t'.join(map(str, r)) + '\n') for r in rows]
def sp_tree(x, drop=()):
    """Species tree of the nine teleosts for one paralog, leaving out the species in drop."""
    T = (('Sfor', 'Aang'), ('Drer', (('Olat', ('Onil', ('Acal', 'Pmar'))), ('Trub', 'Gacu'))))
    def w(n):
        if isinstance(n, str): return None if n in drop else f'{n}_{x}'
        k = [y for y in map(w, n) if y]; return k[0] if len(k) == 1 else '(' + ','.join(k) + ')'
    return w(T)

# Tree of all 63 proteins: separates the two families and gives the identities. It does not fix the root inside FLOT2:
# the fly and amphioxus sequences are so distant that two root positions are equally likely. The family trees below
# therefore use vertebrates only and are rooted between ray-finned fishes and lobe-finned vertebrates (known species tree).
full = align(list(P), f'{W}/full')
run([IQ, '-s', f'{W}/full.aln', '-m', 'MFP', '-B', '1000', '-alrt', '1000', '-T', '2', '--seed', '1', '--redo', '-quiet', '--prefix', f'{W}/full'])
shutil.copy(f'{W}/full.treefile', f'{O}/flotillin_63.treefile')
pid = lambda a, b: round(100 * sum(x == y for x, y in zip(full[a], full[b]) if '-' not in (x, y)) / sum('-' not in (x, y) for x, y in zip(full[a], full[b])), 1)
tsv('identity', ['zebrafish_gene', 'to_human_ortholog', 'to_paralog', 'to_gar'],
    [[g, pid(f'Drer_{g}', f'Hsap_{g[:5]}'), pid(f'Drer_{g}', f"Drer_{g[:5]}{'b' if g[-1] == 'a' else 'a'}"), pid(f'Drer_{g}', f'Locu_{g[:5]}')] for g in ('flot1a', 'flot1b', 'flot2a', 'flot2b')])

# vertebrate-only tree of each family (Figure 1): three searches, most likely tree kept
loglik = lambda p: float(re.search(r'Log-likelihood of the tree: (-[\d.]+)', open(p + '.iqtree').read()).group(1))
for fam in ('flot1', 'flot2'):
    f = f'{W}/{fam}_vert'; align([k for k in P if fam in k and k[:4] not in ('Bflo', 'Dmel')], f)
    run([IQ, '-s', f + '.aln', '-m', 'MF', '-T', '2', '--seed', '1', '--redo', '-quiet', '--prefix', f + '_model'])
    m = re.search(r'according to BIC: (\S+)', open(f + '_model.iqtree').read()).group(1); r = []
    for seed in '123':
        p = f'{f}_{seed}'; run([IQ, '-s', f + '.aln', '-m', m, '-B', '1000', '-alrt', '1000', '-T', '2', '--seed', seed, '--redo', '-quiet', '--prefix', p]); r.append((loglik(p), p))
    print(fam, m, r, flush=True); shutil.copy(max(r)[1] + '.treefile', f'{O}/{fam}_vertebrates.treefile')

# relative-rate tests, topology tests
rr, topo = [], []
for fam in ('flot2', 'flot1'):
    A = align([k for k in P if fam in k and 'like' not in k and k[:4] not in ('Mmus', 'Xtro', 'Bflo', 'Dmel')], f'{W}/{fam}_rr')
    for o, nm in (('Locu', 'gar'), ('Aoce', 'bowfin'), ('Psen', 'bichir'), ('Ecal', 'reedfish'), ('Lcha', 'coelacanth'), ('Hsap', 'human')):
        for s in TEL:
            t = [c for c in zip(A[f'{s}_{fam}a'], A[f'{s}_{fam}b'], A[f'{o}_{fam}']) if '-' not in c]
            a = sum(x != z and y == z for x, y, z in t); b = sum(y != z and x == z for x, y, z in t)
            rr.append([fam, nm, s, a, b, chi2.sf((a - b) ** 2 / (a + b), 1)])
    align([k for k in P if fam in k and k[:4] in TEL + ['Locu', 'Aoce', 'Psen', 'Ecal', 'Arut']], f'{W}/{fam}')
    run([IQ, '-s', f'{W}/{fam}.aln', '-m', 'MFP', '-B', '1000', '-alrt', '1000', '-T', '2', '--seed', '1', '--redo', '-quiet', '--prefix', f'{W}/{fam}.ml'])
    m = re.search(r'according to BIC: (\S+)', open(f'{W}/{fam}.ml.iqtree').read()).group(1)
    a, b = sp_tree(fam + 'a'), sp_tree(fam + 'b'); hol = f'(Locu_{fam},Aoce_{fam})'; rest = f'((Arut_{fam},Arut_{fam}x),(Psen_{fam},Ecal_{fam}))'
    open(f'{W}/{fam}.trees', 'w').write(open(f'{W}/{fam}.ml.treefile').read() + f'((({a},{b}),{hol}),{rest});\n(({b},({a},{hol})),{rest});\n')
    run([IQ, '-s', f'{W}/{fam}.aln', '-m', m, '-z', f'{W}/{fam}.trees', '-zb', '10000', '-au', '-n', '0', '-T', '2', '--seed', '1', '--redo', '-quiet', '--prefix', f'{W}/{fam}.au'])
    x = open(f'{W}/{fam}.au.iqtree').read(); x = x[x.find('USER TREES'):]
    for lab, l in zip(('maximum likelihood', 'teleost duplication, holosteans outside', 'holosteans grouped with copy a'), re.findall(r'^\s+[123]\s+(-\d.*)$', x, re.M)):
        v = [y for y in l.split() if y not in '+-']; topo.append([fam, m, lab, v[1], v[-1]])
for o in {r[1] for r in rr}:                                   # Benjamini-Hochberg over the 18 tests of each outgroup
    i = [k for k, r in enumerate(rr) if r[1] == o]
    for k, q in zip(i, false_discovery_control([rr[k][5] for k in i])): rr[k].append(q)
tsv('relative_rate', ['pair', 'outgroup', 'species', 'unique_to_a', 'unique_to_b', 'p', 'q_BH_18_tests'], rr)
tsv('topology', ['family', 'model', 'tree', 'delta_lnL', 'p_AU'], topo)
