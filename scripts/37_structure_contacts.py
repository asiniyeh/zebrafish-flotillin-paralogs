"""Contacts of flotillin-2 residues 45-68 (the alternative exon) in two cryo-EM models of the human flotillin complex (Table S7c):
PDB 9BQ2 (exon version 2) and 9L3G (version 1). Any atom within 4.5 A of any atom of the neighbour; contacts are pooled over
all flotillin-2 chains in the file. Output: out/matched/structure_contacts.tsv"""
import gzip, os, re, urllib.request
import numpy as np
from scipy.spatial import cKDTree
D, O, CUT = 'data/structures', 'out/matched', 4.5; os.makedirs(D, exist_ok=True); os.makedirs(O, exist_ok=True)
AA = dict(ALA='A', ARG='R', ASN='N', ASP='D', CYS='C', GLN='Q', GLU='E', GLY='G', HIS='H', ILE='I', LEU='L', LYS='K', MET='M', PHE='F', PRO='P', SER='S', THR='T', TRP='W', TYR='Y', VAL='V')
def load(pdb):
    p = f'{D}/{pdb}.cif.gz'
    if not os.path.exists(p): urllib.request.urlretrieve(f'https://files.rcsb.org/download/{pdb}.cif.gz', p)
    head, at = [], []
    for l in gzip.open(p, 'rt'):
        if l.startswith('_atom_site.'): head.append(l.strip()[11:])
        elif l.startswith(('ATOM ', 'HETATM ')) and head: at.append(l.split())
    at = [dict(zip(head, a)) for a in at]; at = [a for a in at if a['label_comp_id'] in AA and a['pdbx_PDB_model_num'] == '1']
    c = {}
    for a in at: c.setdefault(a['auth_asym_id'], []).append((int(a['auth_seq_id']), AA[a['label_comp_id']], [float(a['Cartn_' + x]) for x in 'xyz']))
    return c
def kind(ch):
    """Flotillin-1 or -2, from residues that differ between the human proteins (Tyr160 and His155; Tyr163 and Trp36)."""
    s = {n: a for n, a, _ in ch}
    if s.get(160) == 'Y' and s.get(155) == 'H': return 1
    if s.get(163) == 'Y': return 2
rows = []
for pdb, v in (('9BQ2', 2), ('9L3G', 1)):
    C = load(pdb); K = {k: kind(c) for k, c in C.items()}; f1 = [x for k, c in C.items() if K[k] == 1 for x in c]; f2 = [k for k in C if K[k] == 2]
    print(pdb, 'chains: flotillin-1', sum(x == 1 for x in K.values()), 'flotillin-2', len(f2), 'other', sum(x is None for x in K.values()))
    T = cKDTree([x[2] for x in f1])
    for r in range(45, 69):
        near, tyr, aa = set(), False, set()
        for k in f2:
            me = np.array([x[2] for x in C[k] if x[0] == r]); y = np.array([x[2] for x in C[k] if x[0] == 163])
            if not len(me): continue
            aa |= {x[1] for x in C[k] if x[0] == r}; near |= {f1[i][:2] for q in T.query_ball_point(me, CUT) for i in q}
            tyr |= bool((np.linalg.norm(me[:, None] - y[None], axis=2) <= CUT).any())
        rows.append([pdb, v, r, '/'.join(sorted(aa)) or 'not modelled', ', '.join(f'{a}{n}' for n, a in sorted(near)) or 'none', 'yes' if tyr else 'no'])
with open(f'{O}/structure_contacts.tsv', 'w') as f:
    f.write('pdb\texon_version\tflot2_residue\tamino_acid\tflot1_residues_within_4.5A\twithin_4.5A_of_Tyr163_same_chain\n'); f.writelines('\t'.join(map(str, r)) + '\n' for r in rows)