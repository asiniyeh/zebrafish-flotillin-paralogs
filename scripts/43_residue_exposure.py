"""Secondary structure, exposed surface and depth of flotillin-2 residues 45-68 in PDB 9BQ2 and 9L3G (Table S8o). Run after 37,
which downloads the two files. Secondary structure: strands given in the deposited file. Exposed surface: Shrake-Rupley with
Bondi radii, a 1.4 A probe and 60 points per atom, as a percentage of the empirical maximum of Tien et al. (2013), for the first
flotillin-2 chain; hydrogen atoms are used where the file has them (9BQ2). Depth: distance along the cage axis (z in both files)
between the alpha carbons of the residue and of Trp36, averaged over the flotillin-2 chains. Output: out/matched/residue_exposure.tsv"""
import gzip
import numpy as np
from scipy.spatial import cKDTree
RAD = dict(H=1.2, C=1.7, N=1.55, O=1.52, S=1.8); PROBE, NP = 1.4, 60; RES = range(45, 69)
AA = dict(ALA='A', ARG='R', ASN='N', ASP='D', CYS='C', GLN='Q', GLU='E', GLY='G', HIS='H', ILE='I', LEU='L', LYS='K', MET='M', PHE='F', PRO='P', SER='S', THR='T', TRP='W', TYR='Y', VAL='V')
TOP = dict(A=121, R=265, N=187, D=187, C=148, E=214, Q=214, G=97, H=216, I=195, L=191, K=230, M=203, F=228, P=154, S=143, T=163, W=264, Y=255, V=165)
i = np.arange(NP); z = 1 - (2 * i + 1) / NP; r = np.sqrt(1 - z * z); t = np.pi * (3 - 5 ** .5) * i; SPHERE = np.c_[np.cos(t) * r, np.sin(t) * r, z]      # golden spiral
def load(pdb):
    head, C, strand = [], {}, {}
    for l in gzip.open(f'data/structures/{pdb}.cif.gz', 'rt'):
        if l.startswith('_'): head = (head if head and l.split('.')[0] == head[0].split('.')[0] else []) + [l.split()[0]]; continue
        v = l.split(); d = dict(zip([h.split('.')[1] for h in head], v)) if head and '.' in head[0] and len(v) == len(head) else {}
        if 'Cartn_x' in d and d['label_comp_id'] in AA: C.setdefault(d['auth_asym_id'], []).append((int(d['auth_seq_id']), AA[d['label_comp_id']], d['label_atom_id'], d['type_symbol'], [float(d['Cartn_' + x]) for x in 'xyz']))
        elif head and head[0].startswith('_struct_sheet_range.') and d: strand.setdefault(d['beg_auth_asym_id'], set()).update(range(int(d['beg_auth_seq_id']), int(d['end_auth_seq_id']) + 1))
    return C, strand
def exposed(sel, env):
    """Accessible surface of each residue in sel, with the atoms of env around it."""
    X = np.array([a[4] for a in env]); R = np.array([RAD[a[3]] for a in env]) + PROBE; T = cKDTree(X); out = {}
    for a in sel:
        q, c = RAD[a[3]] + PROBE, np.array(a[4]); n = [j for j in T.query_ball_point(c, q + R.max()) if np.abs(X[j] - c).max() > 1e-6]
        free = (((c + q * SPHERE)[:, None] - X[n][None]) ** 2).sum(2) >= R[n] ** 2; out[a[0]] = out.get(a[0], 0) + free.all(1).mean() * 4 * np.pi * q * q
    return out
with open('out/matched/residue_exposure.tsv', 'w') as f:
    f.write('structure\texon_version\tresidue\tamino_acid\tsecondary_structure\texposed_in_complex_pct\texposed_alone_pct\tdepth_below_Trp36_A\n')
    for pdb, v in (('9BQ2', 2), ('9L3G', 1)):
        C, strand = load(pdb); S = {k: {a[0]: a[1] for a in c} for k, c in C.items()}; two = [k for k in C if S[k].get(163) == 'Y' and S[k].get(36) == 'W']; k = two[0]
        sel = [a for a in C[k] if a[0] in RES]; A, B = exposed(sel, [a for c in C.values() for a in c]), exposed(sel, C[k])
        ca = [{a[0]: a[4][2] for a in C[q] if a[2] == 'CA'} for q in two]
        for n in RES:
            aa = S[k][n]; f.write(f"{pdb}\t{v}\t{n}\t{aa}\t{'strand' if n in strand[k] else 'coil or turn'}\t{100 * A[n] / TOP[aa]:.0f}\t{100 * B[n] / TOP[aa]:.0f}\t{abs(np.mean([c[n] - c[36] for c in ca])):.0f}\n")