"""Tajima's (1993) relative-rate test, protein level: for paralogs A and B with outgroup O (spotted gar),
m1 = sites where A differs and B = O; m2 = sites where B differs and A = O; chi2 = (m1-m2)^2/(m1+m2), 1 df.
Gap columns in any of the three sequences are skipped. Run per teleost species for flot1a/1b and flot2a/2b."""
import csv
from math import erf, sqrt
from scipy.stats import chi2
seqs = {}; h = None
for l in open('out/phylo/flot_dr.aln'):
    l = l.strip()
    if l.startswith('>'): h = l[1:]; seqs[h] = ''
    else: seqs[h] += l
ids = {l.split('\t')[0]: l.split('\t') for l in open('out/phylo/id_map.tsv')}
# assign paralog labels per species from gene names / products (cichlid & medaka LOCs mapped via neighbours earlier)
lab = {}
for tid, (t, sp, g, p, n) in ids.items():
    if tid not in seqs: continue
    lab.setdefault(sp, {})[g] = tid
paralogs = {  # flot2a = 'flotillin-2a'-annotated copy; flot2b = the other ('flotillin-2') copy
 'Danio_rerio': {'flot1a': 'flot1a', 'flot1b': 'flot1b', 'flot2a': 'flot2a', 'flot2b': 'flot2b'},
 'Oreochromis_niloticus': {'flot1a': 'flot1a', 'flot1b': 'flot1b', 'flot2a': 'LOC100700865', 'flot2b': 'LOC100710678'},
 'Astatotilapia_calliptera': {'flot1a': 'flot1a', 'flot1b': 'flot1b', 'flot2a': 'LOC113030224', 'flot2b': 'LOC113036415'},
 'Pelmatolapia_mariae': {'flot1a': 'flot1a', 'flot1b': 'flot1b', 'flot2a': 'LOC134637856', 'flot2b': 'LOC134640936'},
 'Oryzias_latipes': {'flot1a': 'flot1a', 'flot1b': 'flot1b', 'flot2a': 'LOC101169802', 'flot2b': 'LOC101164911'},
 'Gasterosteus_aculeatus': {'flot1a': 'LOC120826874', 'flot1b': 'flot1b', 'flot2a': 'LOC120822621', 'flot2b': 'LOC120816123'},
}
gar = {'flot1': lab['Lepisosteus_oculatus']['LOC138242980'], 'flot2': lab['Lepisosteus_oculatus']['LOC102694252']}
out = open('out/relative_rate_tajima.tsv', 'w')
out.write('species\tpair\tm_a\tm_b\tchi2\tp\tfaster\n')
for sp, d in paralogs.items():
    for fam in ['flot1', 'flot2']:
        A = seqs[lab[sp][d[fam + 'a']]]; B = seqs[lab[sp][d[fam + 'b']]]; O = seqs[gar[fam]]
        ma = mb = 0
        for a, b, o in zip(A, B, O):
            if '-' in (a, b, o): continue
            if a != o and b == o: ma += 1
            elif b != o and a == o: mb += 1
        x = (ma - mb) ** 2 / (ma + mb) if ma + mb else 0
        p = chi2.sf(x, 1)
        fast = fam + ('a' if ma > mb else 'b')
        out.write(f'{sp}\t{fam}a_vs_{fam}b\t{ma}\t{mb}\t{x:.2f}\t{p:.3g}\t{fast}\n')
        print(f'{sp[:22]:22} {fam}: a-unique={ma:3d} b-unique={mb:3d} chi2={x:5.2f} p={p:.3g} faster={fast}')
