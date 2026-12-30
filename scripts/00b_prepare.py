"""Small inputs the later scripts read (run after 00_download.sh; needs BLAST+ on the PATH).
  prepare: human FLOT1/FLOT2 queries and BLASTP hits in the 15 proteomes (before 01_extract_flot.py)
  tables : coding-exon lengths, named protein set, known functional sites (after 01_extract_flot.py)"""
import csv, gzip, os, re, subprocess, sys, tempfile
R, O = 'data/ref', 'out'; SP = [l.split()[0] for l in open(f'{R}/assemblies.tsv')]
os.makedirs(f'{O}/expr', exist_ok=True); os.makedirs(f'{O}/phylo', exist_ok=True)
AB = dict(Danio_rerio='Drer', Oryzias_latipes='Olat', Gasterosteus_aculeatus='Gacu', Takifugu_rubripes='Trub', Oreochromis_niloticus='Onil',
          Astatotilapia_calliptera='Acal', Pelmatolapia_mariae='Pmar', Lepisosteus_oculatus='Locu', Latimeria_chalumnae='Lcha', Xenopus_tropicalis='Xtro',
          Gallus_gallus='Ggal', Homo_sapiens='Hsap', Mus_musculus='Mmus', Branchiostoma_floridae='Bflo', Drosophila_melanogaster='Dmel')
def fasta(f):
    k = None; d = {}
    for l in (gzip.open(f, 'rt') if f.endswith('.gz') else open(f)):
        if l[0] == '>': k = l[1:].strip(); d[k] = []
        else: d[k].append(l.strip())
    return {k: ''.join(v) for k, v in d.items()}
if sys.argv[1] == 'prepare':
    H = fasta(f'{R}/Homo_sapiens.protein.faa.gz'); q = {}
    for n in '12':
        c = {k: v for k, v in H.items() if re.search(rf'flotillin-{n} ', k) and k.startswith('NP_')}; k = max(c, key=lambda k: (len(c[k]), k)); q[f'FLOT{n}'] = (k.split()[0], c[k])
    print({k: (v[0], len(v[1])) for k, v in q.items()})
    open(f'{O}/query_hs.faa', 'w').write(''.join(f'>{k}|{v[0]}\n{v[1]}\n' for k, v in q.items()))
    with open(f'{O}/blast_hs_vs_proteomes.tsv', 'w') as out, tempfile.TemporaryDirectory() as T:
        for s in SP:
            subprocess.run(f'zcat {R}/{s}.protein.faa.gz > {T}/p.faa', shell=True, check=True)
            subprocess.run(['makeblastdb', '-in', f'{T}/p.faa', '-dbtype', 'prot', '-out', f'{T}/p'], check=True, capture_output=True)
            r = subprocess.run(['blastp', '-query', f'{O}/query_hs.faa', '-db', f'{T}/p', '-evalue', '1e-30', '-outfmt', '6', '-max_target_seqs', '200', '-num_threads', '2'], check=True, capture_output=True, text=True).stdout
            out.write(''.join(f'{s}\t{l}\n' for l in r.splitlines()))
else:
    G = list(csv.DictReader(open(f'{O}/flot_ref_genes.tsv'), delimiter='\t')); P = fasta(f'{O}/flot_ref_proteins.faa')
    with open(f'{O}/phylo/flot_dr.faa', 'w') as f:
        for r in G: f.write(f">{AB[r['species']]}_{r['gene']}_{r['protein'].replace('.', '_')}\n{P['|'.join((r['species'], r['gene'], r['protein']))]}\n")
    with open(f'{O}/flot_ref_exons.tsv', 'w') as f:
        f.write('species\tgene\tprotein\tn_coding_exons\texon_lengths_nt\n')
        for s in SP:
            want = {r['protein']: r for r in G if r['species'] == s}; ex = {p: set() for p in want}
            for l in gzip.open(f'{R}/{s}.genomic.gff.gz', 'rt'):
                p = l.split('\t')
                if len(p) > 8 and p[2] == 'CDS':
                    m = re.search(r'protein_id=([^;\s]+)', p[8]); g = re.search(r'gene=([^;\s]+)', p[8])
                    if m and m[1] in want and g and g[1] == want[m[1]]['gene'] and p[0] == want[m[1]]['seqid']: ex[m[1]].add((int(p[3]), int(p[4]), p[6]))
            for p, r in want.items():
                e = sorted(ex[p], reverse=r['strand'] == '-'); f.write(f"{s}\t{r['gene']}\t{p}\t{len(e)}\t{','.join(str(b - a + 1) for a, b, _ in e)}\n")
    # known functional sites of the human proteins, mapped by global alignment
    from Bio import Align
    from Bio.Align import substitution_matrices
    al = Align.PairwiseAligner(mode='global', substitution_matrix=substitution_matrices.load('BLOSUM62'), open_gap_score=-11, extend_gap_score=-1, end_gap_score=-.5)
    SITES = {'2': [('Myristoylation', 'G', 2), ('Palmitoylation', 'C', 4), ('Palmitoylation', 'C', 19), ('Palmitoylation', 'C', 20), ('Fyn phosphorylation', 'Y', 163)],
             '1': [('Palmitoylation', 'C', 34), ('Fyn phosphorylation', 'Y', 160)]}
    Q = {k.split('|')[0]: v for k, v in fasta(f'{O}/query_hs.faa').items()}
    with open(f'{O}/functional_sites.tsv', 'w') as f:
        f.write('human_protein\tmodification\thuman_site\tzebrafish_gene\tzebrafish_protein\tzebrafish_site\tconserved\n')
        for n, L in SITES.items():
            for r in [r for r in G if r['species'] == 'Danio_rerio' and r['gene'].startswith(f'flot{n}')]:
                h, z = Q[f'FLOT{n}'], P['|'.join((r['species'], r['gene'], r['protein']))]; mp = {}
                for (a, b), (c, d) in zip(*al.align(h, z)[0].aligned): mp.update(zip(range(a, b), range(c, d)))
                for mod, aa, i in L:
                    assert h[i - 1] == aa, (n, i, h[i - 1]); j = mp.get(i - 1)
                    f.write(f"FLOT{n}\t{mod}\t{aa}{i}\t{r['gene']}\t{r['protein']}\t{'gap' if j is None else z[j] + str(j + 1)}\t{'yes' if j is not None and z[j] == aa else 'no'}\n")
