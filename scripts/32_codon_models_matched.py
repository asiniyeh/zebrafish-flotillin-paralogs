"""Codon branch models (PAML codeml) and RELAX (HyPhy) on matched isoforms, with and without medaka (run after 30).
Needs mafft, codeml and hyphy on the PATH. Output: out/matched/codon_models.tsv"""
import io, json, os, re, subprocess
from Bio import SeqIO
from scipy.stats import chi2
O = 'out/matched'; W = f'{O}/work'; os.makedirs(W, exist_ok=True)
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

# codon models
def codons(ks, out):
    A = align(ks, out); ix = {k: -1 for k in ks}; seq = {k: '' for k in ks}
    for col in zip(*(A[k] for k in ks)):
        for k, c in zip(ks, col): ix[k] += c != '-'
        if '-' not in col:
            for k in ks: seq[k] += CDS[k][3 * ix[k]:3 * ix[k] + 3]
    return seq
def tag(t, l): return re.sub(r'\)(?=[,)]|$)', ')' + l, re.sub(r'([A-Z][a-z]{3}_flot\d[ab])', r'\1' + l, t))
def codeml(d, seq, tree, model):
    os.makedirs(d, exist_ok=True); n = len(next(iter(seq.values())))
    open(d + '/s.phy', 'w').write(f' {len(seq)} {n}\n' + ''.join(f'{k}  {s}\n' for k, s in seq.items())); open(d + '/t.nwk', 'w').write(f' {len(seq)} 1\n{tree}\n')
    c = dict(seqfile='s.phy', treefile='t.nwk', outfile='o.txt', noisy=0, verbose=0, runmode=0, seqtype=1, CodonFreq=2, clock=0, model=model,
             NSsites=0, icode=0, fix_kappa=0, kappa=2, fix_omega=0, omega=.1, cleandata=1)
    open(d + '/codeml.ctl', 'w').write(''.join(f'{k} = {v}\n' for k, v in c.items())); run(['codeml', 'codeml.ctl'], cwd=d); o = open(d + '/o.txt').read()
    w = re.search(r'w \(dN/dS\) for branches:\s+(.*)', o) or re.search(r'omega \(dN/dS\) =\s+(.*)', o)
    return float(re.search(r'lnL\(.*?\):\s+(-[\d.]+)', o).group(1)), w.group(1).split()
def relax(f, seeds=(1, 2)):
    """RELAX with 10 starting points for each seed; keeps the fit with the best likelihood. The search can stop at a poor
    optimum, so a fit is refused if it is worse than the simpler model nested in it (one omega per branch set)."""
    ps = [subprocess.Popen(['hyphy', 'CPU=1', 'relax', '--alignment', f + '.fa', '--tree', f + '.nwk', '--test', 'T', '--reference', 'R', '--models', 'Minimal',
                            '--starting-points', '10', '--grid-size', '500', '--output', f'{f}_{n}.json', f'ENV=RANDOM_SEED={n};'],
                           stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL) for n in seeds]
    if any([p.wait() for p in ps]): raise RuntimeError('hyphy failed: ' + f)
    js = [json.load(open(f'{f}_{n}.json')) for n in seeds]; L = lambda j, m: j['fits'][m]['Log Likelihood']
    best = max(L(j, 'RELAX alternative') for j in js); null = max(L(j, 'RELAX null') for j in js)
    j = max(js, key=lambda j: L(j, 'RELAX alternative'))
    if best < L(j, 'MG94xREV with separate rates for branch sets'): raise RuntimeError(f'RELAX did not converge: {f}')
    print(f, 'lnL (alternative, null) by seed:', [(round(L(j, 'RELAX alternative'), 2), round(L(j, 'RELAX null'), 2)) for j in js])
    return {**j['test results'], 'p-value': chi2.sf(max(0, 2 * (best - null)), 1)}
rows = []
for fam in ('flot2', 'flot1'):
    ks = [f'{s}_{fam}{g}' for g in 'ab' for s in TEL] + [f'{o}_{fam}' for o in ('Locu', 'Aoce', 'Psen', 'Ecal')]; S = codons(ks, f'{W}/{fam}_codon')
    for lab, drop in (('nine teleosts', ()), ('without medaka', ('Olat',))):
        s = {k: v for k, v in S.items() if k[:4] not in drop}; a, b = sp_tree(fam + 'a', drop), sp_tree(fam + 'b', drop); d = f"{W}/{fam}_{'noOlat' if drop else 'all'}"
        T = lambda a, b: f'(({a},{b}),(Locu_{fam},Aoce_{fam}),(Psen_{fam},Ecal_{fam}));'
        l0, w0 = codeml(d + '_M0', s, T(a, b), 0); l2, w2 = codeml(d + '_M2', s, T(a, tag(b, ' #1')), 2)
        rows.append([fam, lab, len(next(iter(s.values()))) // 3, 'codeml two-ratio', f'omega b = {w2[1]}; other branches = {w2[0]}', chi2.sf(max(0, 2 * (l2 - l0)), 1)])
        if fam == 'flot1' and drop: continue
        f = d + '_relax'; open(f + '.fa', 'w').write(''.join(f'>{k}\n{v}\n' for k, v in s.items())); open(f + '.nwk', 'w').write(T(tag(a, '{R}'), tag(b, '{T}')))
        j = relax(f); rows.append([fam, lab, len(next(iter(s.values()))) // 3, 'RELAX (b test, a reference)', f"K = {j['relaxation or intensification parameter']:.3f}", j['p-value']])
        print(rows[-2:], flush=True)
tsv('codon_models', ['pair', 'species', 'codons', 'model', 'estimate', 'p'], rows)
