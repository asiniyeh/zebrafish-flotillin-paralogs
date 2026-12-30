"""One flotillin protein and coding sequence per gene, with FLOT2 isoforms matched for the alternative exon.
Also searches the genomic sequence of 27 vertebrate FLOT2 genes for both versions of that exon.

Why: many FLOT2 genes encode two 428-residue isoforms that differ only in one coding exon (residues 45-68 in zebrafish
flot2a). v1.0.0 compared version 2 of flot2a and gar FLOT2 with version 1 of flot2b, which created false differences.
Version 1 is used here for every gene. Outputs: data/matched/{proteins,cds,isoforms}.json, out/matched/{proteins_used,alt_exon}.tsv"""
import json, os, re, time, urllib.parse, urllib.request
D, O = 'data/matched', 'out/matched'
os.makedirs(D, exist_ok=True); os.makedirs(O, exist_ok=True)
E = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
V1, V2 = 'ITLEIMTLQPKCEDVETAEGVAIT', 'LSLEIMTILCRCENIETSEGVPLD'   # zebrafish flot2a
SP = {'Drer': 'Danio rerio', 'Olat': 'Oryzias latipes', 'Trub': 'Takifugu rubripes', 'Gacu': 'Gasterosteus aculeatus',
      'Onil': 'Oreochromis niloticus', 'Acal': 'Astatotilapia calliptera', 'Pmar': 'Pelmatolapia mariae', 'Sfor': 'Scleropages formosus',
      'Aang': 'Anguilla anguilla', 'Locu': 'Lepisosteus oculatus', 'Aoce': 'Amia ocellicauda', 'Psen': 'Polypterus senegalus',
      'Ecal': 'Erpetoichthys calabaricus', 'Arut': 'Acipenser ruthenus', 'Lcha': 'Latimeria chalumnae', 'Xtro': 'Xenopus tropicalis',
      'Ggal': 'Gallus gallus', 'Hsap': 'Homo sapiens', 'Mmus': 'Mus musculus', 'Bflo': 'Branchiostoma floridae', 'Dmel': 'Drosophila melanogaster'}
# NCBI Gene IDs; None = look up by gene symbol
GENES = {
 'Drer': dict(flot1a='561345', flot1b='245697', flot2a='245698', flot2b='393612'),
 'Olat': dict(flot1a=None, flot1b=None, flot2a='101169802', flot2b='101164911'),
 'Trub': dict(flot1a='100049641', flot1b=None, flot2a='100049642', flot2b='100049643'),
 'Gacu': dict(flot1a='120826874', flot1b=None, flot2a='120822621', flot2b='120816123'),
 'Onil': dict(flot1a=None, flot1b=None, flot2a='100700865', flot2b='100710678'),
 'Acal': dict(flot1a=None, flot1b=None, flot2a='113030224', flot2b='113036415'),
 'Pmar': dict(flot1a=None, flot1b=None, flot2a='134637856', flot2b='134640936'),
 'Sfor': dict(flot1a='108926584', flot1b=None, flot2a='108936250', flot2b='108938262'),
 'Aang': dict(flot1a=None, flot1b=None, flot2a='118234910', flot2b='118209272'),
 'Locu': dict(flot1='138242980', flot2='102694252'), 'Aoce': dict(flot1='136711143', flot2='136718280'),
 'Psen': dict(flot1='120539666', flot2='120531427'), 'Ecal': dict(flot1='114656464', flot2='114655756'),
 'Arut': dict(flot1='117971313', flot1x='117434129', flot2='117430649', flot2x='117429877'),
 'Lcha': dict(flot1='102345313', flot2='102347104'), 'Hsap': dict(flot1='10211', flot2='2319'),
 'Ggal': dict(flot1='101751397', flot2='417579'), 'Mmus': dict(flot1='14251', flot2='14252'),
 'Xtro': dict(flot1='733927', flot2='496443', flot2like='100490322'),
 'Bflo': dict(flot1='118420477', flot2='118425550'), 'Dmel': dict(flot1='36726', flot2='32425')}

def get(u):
    for k in range(6):
        time.sleep(.4)                       # NCBI allows three requests a second without a key
        try: return urllib.request.urlopen(E + u, timeout=90).read().decode()
        except OSError:
            if k == 5: raise
            time.sleep(3 * (k + 1))
js = lambda u: json.loads(get(u))
def linked(gene, db, name):
    return [str(i) for i in js(f'elink.fcgi?dbfrom=gene&db={db}&linkname={name}&retmode=json&id={gene}')['linksets'][0]['linksetdbs'][0]['links']][:60]
def isoforms(gene):
    """{protein accession: coding sequence} for every RefSeq mRNA of the gene."""
    fa = get('efetch.fcgi?db=nuccore&rettype=fasta_cds_na&retmode=text&id=' + ','.join(linked(gene, 'nuccore', 'gene_nuccore_refseqrna')))
    r = {}
    for x in fa.split('>')[1:]:
        h, s = x.split('\n', 1); m = re.search(r'protein_id=([^\]]+)', h); s = s.replace('\n', '').upper()
        if m and len(s) % 3 == 0: r[m.group(1)] = s
    return r
AA = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
COD = {a + b + c: AA[16 * i + 4 * j + k] for i, a in enumerate('TCAG') for j, b in enumerate('TCAG') for k, c in enumerate('TCAG')}
trans = lambda s: ''.join(COD.get(s[i:i + 3], 'X') for i in range(0, len(s) - 2, 3))
def match(p, m): return max((sum(x == y for x, y in zip(p[i:i + len(m)], m)) for i in range(len(p) - len(m) + 1)), default=0)
def genomic_match(gene, motifs):
    g = js(f'esummary.fcgi?db=gene&retmode=json&id={gene}')['result'][gene]['genomicinfo'][0]
    a, b = sorted((int(g['chrstart']), int(g['chrstop'])))
    s = ''.join(get(f"efetch.fcgi?db=nuccore&rettype=fasta&retmode=text&id={g['chraccver']}&seq_start={a + 1}&seq_stop={b + 1}").split('\n')[1:]).upper()
    rc = s.translate(str.maketrans('ACGTN', 'TGCAN'))[::-1]
    frames = [trans(x[f:]) for x in (s, rc) for f in range(3)]
    return len(s), [max(match(p, m) for p in frames) for m in motifs]

prot, cds, iso, exon = {}, {}, {}, []
for sp, gs in GENES.items():
    for g, gid in gs.items():
        if gid is None:
            r = js('esearch.fcgi?db=gene&retmode=json&term=' + urllib.parse.quote(f'{g}[sym] AND "{SP[sp]}"[orgn] AND alive[prop]'))['esearchresult']['idlist']
            assert len(r) == 1, (sp, g, r); gid = r[0]
        n = f'{sp}_{g}'; I = isoforms(gid); P = {a: trans(s).rstrip('*') for a, s in I.items()}; iso[n] = P
        vertebrate_flot2 = g.startswith('flot2') and g != 'flot2like' and sp not in ('Bflo', 'Dmel')
        ok = {a: p for a, p in P.items() if match(p, V1) > match(p, V2) and match(p, V1) >= 16} if vertebrate_flot2 else P
        # longest isoform; for FLOT2 the one closest to 428 residues among those that carry version 1
        best = min(ok, key=lambda a: (abs(len(ok[a]) - 428) if vertebrate_flot2 else -len(ok[a]), not a.startswith('NP'), a))
        prot[n] = [best, ok[best]]; cds[n] = I[best]
        if vertebrate_flot2 and sp not in ('Xtro', 'Mmus'):
            v2 = [a for a, p in P.items() if match(p, V2) > match(p, V1) and match(p, V2) >= 16]
            L, (m1, m2) = genomic_match(gid, (V1, V2))
            exon.append([SP[sp], g, gid, L, m1, m2, ','.join(v2) or 'none', 'yes' if m2 >= 19 else 'no'])
        print(n, best, len(ok[best]), 'aa', flush=True)
for k, v in (('proteins', prot), ('cds', cds), ('isoforms', iso)): json.dump(v, open(f'{D}/{k}.json', 'w'))
with open(f'{O}/proteins_used.tsv', 'w') as f:
    f.write('species\tgene\trefseq_protein\tlength_aa\n')
    for n, (a, p) in prot.items(): f.write(f"{SP[n[:4]]}\t{n[5:]}\t{a}\t{len(p)}\n")
with open(f'{O}/alt_exon.tsv', 'w') as f:
    f.write('species\tgene\tgene_id\tgene_length_bp\tbest_match_version1_of_24\tbest_match_version2_of_24\trefseq_isoforms_with_version2\tversion2_found\n')
    for r in exon: f.write('\t'.join(map(str, r)) + '\n')
b = [r for r in exon if r[1] == 'flot2b']; o = [r for r in exon if r[1] != 'flot2b']
print(f"version 2 found: flot2b {sum(r[-1] == 'yes' for r in b)}/{len(b)}; flot2a and single-copy FLOT2 {sum(r[-1] == 'yes' for r in o)}/{len(o)}")
