"""Pick the best miniprot model per C. zillii flotillin locus; write proteins, CDS exon table."""
import re
lines = open('out/czillii_miniprot_trans.gff').read().split('\n')
best, trans, exons, pending = {}, {}, {}, None
for l in lines:
    if l.startswith('##STA'):
        pending = l.split('\t')[1]; continue
    p = l.split('\t')
    if len(p) < 9: continue
    a = dict(x.split('=', 1) for x in p[8].split(';') if '=' in x)
    if p[2] == 'mRNA':
        trans[a['ID']] = pending
        ident = float(a['Identity'])
        if p[0] not in best or ident > best[p[0]][1]:
            best[p[0]] = (a['ID'], ident, a['Target'].split()[0], int(p[3]), int(p[4]), p[6])
    elif p[2] == 'CDS':
        exons.setdefault(a['Parent'], []).append((int(p[3]), int(p[4])))
name = {'CM173323.1': 'flot2b', 'CM173335.1': 'flot2a', 'CM173326.1': 'flot1a', 'CM173327.1': 'flot1b'}
lg = {'CM173323.1': 'LG07', 'CM173335.1': 'LG19', 'CM173326.1': 'LG10', 'CM173327.1': 'LG11'}
out = open('out/czillii_flot_proteins.faa', 'w'); tab = open('out/czillii_flot_models.tsv', 'w')
tab.write('gene\tchrom\tLG\tstart\tend\tstrand\tn_exons\tprotein_len\tbest_query\tidentity\texon_lengths_nt\n')
for k, (mid, ident, tgt, s, e, st) in sorted(best.items(), key=lambda x: name[x[0].split(':')[0]]):
    acc, rng = k.split(':'); off = int(rng.split('-')[0]) - 1
    seq = trans[mid].rstrip('*'); g = name[acc]
    ex = sorted(exons[mid], reverse=(st == '-'))
    out.write(f">Coptodon_zillii|{g}|CZ_{g}\n{seq}\n")
    tab.write(f"{g}\t{acc}\t{lg[acc]}\t{s+off}\t{e+off}\t{st}\t{len(ex)}\t{len(seq)}\t{tgt}\t{ident}\t{','.join(str(b-a+1) for a,b in ex)}\n")
    print(g, lg[acc], s+off, e+off, st, len(ex), 'exons', len(seq), 'aa', tgt.split('|')[0][:12], ident, 'internal_stop' if '*' in seq else 'ok')
out.close(); tab.close()

# ---- Build CDS from genome coordinates; manual curation of flot1a terminal exon ----
import subprocess
code = {}; b = 'TCAG'; aa = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'; n = 0
for x in b:
    for y in b:
        for z in b: code[x+y+z] = aa[n]; n += 1
rc = lambda s: s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))
def fetch(chrom, s, e):
    r = subprocess.run(['samtools', 'faidx', 'data/genome/Czillii.fna', f'{chrom}:{s}-{e}'], capture_output=True, text=True)
    return r.stdout.split('\n', 1)[1].replace('\n', '').upper()
cds_out = open('out/czillii_flot_cds.fna', 'w'); prot_out = open('out/czillii_flot_proteins.faa', 'w')
rows = []
curation = []
for k, (mid, ident, tgt, s, e, st) in sorted(best.items(), key=lambda x: name[x[0].split(':')[0]]):
    acc, rng = k.split(':'); off = int(rng.split('-')[0]) - 1; g = name[acc]
    ex = sorted((a + off, b2 + off) for a, b2 in exons[mid])
    if g == 'flot1a':
        # miniprot read through the last intron; terminal 21-nt exon found 1.4 kb downstream (GT..AG, encodes VASHTG*)
        assert ex[-1][1] > 27915605
        ex[-1] = (ex[-1][0], 27915605); ex.append((27917012, 27917032))
        curation.append('flot1a: exon 11 truncated at 27915605 (donor GT); terminal exon 27917012-27917032 added (acceptor AG); C-terminus VASHTG as in other cichlids')
    nt = ''.join(fetch(acc, a, b2) for a, b2 in ex)
    if st == '-': nt = rc(nt)
    if not nt.endswith(('TAA', 'TAG', 'TGA')):          # miniprot CDS may exclude the stop codon
        stop = fetch(acc, ex[-1][1] + 1, ex[-1][1] + 3) if st == '+' else rc(fetch(acc, ex[0][0] - 3, ex[0][0] - 1))
        if stop in ('TAA', 'TAG', 'TGA'):
            nt += stop
            ex = ex[:-1] + [(ex[-1][0], ex[-1][1] + 3)] if st == '+' else [(ex[0][0] - 3, ex[0][1])] + ex[1:]
    pr = ''.join(code.get(nt[i:i+3], 'X') for i in range(0, len(nt) - 2, 3))
    assert pr.endswith('*') and '*' not in pr[:-1] and len(nt) % 3 == 0, (g, pr[-10:])
    lens = [b2 - a + 1 for a, b2 in (ex if st == '+' else ex[::-1])]
    cds_out.write(f">Coptodon_zillii|{g}|CZ_{g}\n{nt}\n"); prot_out.write(f">Coptodon_zillii|{g}|CZ_{g}\n{pr[:-1]}\n")
    rows.append((g, acc, lg[acc], ex[0][0], ex[-1][1], st, len(ex), len(pr) - 1, tgt, ident, ','.join(map(str, lens))))
    print('CDS', g, len(ex), 'exons', len(pr) - 1, 'aa', pr[-8:])
with open('out/czillii_flot_models.tsv', 'w') as t:
    t.write('gene\tchrom\tLG\tstart\tend\tstrand\tn_coding_exons\tprotein_len\tbest_query\tidentity\texon_lengths_nt\n')
    for r in rows: t.write('\t'.join(map(str, r)) + '\n')
open('out/czillii_curation_log.txt', 'w').write('\n'.join(curation) + '\n')
