"""Peptides of the zebrafish flotillins in public proteomics data (Table S8m): peptides that the EMBL-EBI Proteins API maps to
the UniProt entries of the four genes (PeptideAtlas, zebrafish build), assigned to copies by exact match, with leucine and
isoleucine treated as one residue. Output: out/expr/peptides.tsv"""
import json, os, urllib.error, urllib.request
O = 'out/expr'; os.makedirs(O, exist_ok=True); G = ['flot1a', 'flot1b', 'flot2a', 'flot2b']; IL = lambda s: s.replace('I', 'L')
V = {'version 1': 'ITLEIMTLQPKCEDVETAEGVAIT', 'version 2': 'LSLEIMTILCRCENIETSEGVPLD'}          # alternative exon of flot2a
def get(u):
    return json.load(urllib.request.urlopen(urllib.request.Request('https://www.ebi.ac.uk/proteins/api/' + u, headers={'Accept': 'application/json'}), timeout=60))
seq, pep = {g: {} for g in G}, {}
for g in G:
    for p in get(f'proteins?offset=0&size=100&taxid=7955&gene={g}'): seq[g][p['accession']] = IL(p['sequence']['sequence'])
    for a in seq[g]:
        if '-' in a: continue                                       # isoform entries have no record of their own
        try: F = get(f'proteomics/nonPtm/{a}')['features']
        except urllib.error.HTTPError as e:
            if e.code == 404: continue                              # no peptide mapped to this entry
            raise
        for f in F:
            i = [e['source']['id'] for e in f.get('evidences', []) if e.get('source', {}).get('name') == 'PeptideAtlas']
            if i: pep[f['peptide']] = i[0]
rows = []
for p, i in pep.items():
    hit = [g for g in G if any(IL(p) in s for s in seq[g].values())]
    ex = [v for v, m in V.items() if any(IL(p)[k:k + 8] in IL(m) for k in range(len(p) - 7))] if hit and hit[0][:5] == 'flot2' else []
    rows.append([p, len(p), '/'.join(hit), ex[0] if ex else '', i])
rows.sort(key=lambda r: (r[2], r[0]))
with open(f'{O}/peptides.tsv', 'w') as f: f.write('peptide\tlength\tproteins\texon_version\tpeptideatlas_id\n'); f.writelines('\t'.join(map(str, r)) + '\n' for r in rows)
print(len(rows), 'peptides;', sum(r[3] == 'version 2' for r in rows), 'specific to exon version 2')