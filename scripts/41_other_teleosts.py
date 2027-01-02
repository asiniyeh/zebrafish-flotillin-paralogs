"""flot1 and flot2 copies in tissue libraries of medaka, stickleback, fugu and Astatotilapia calliptera (Table S8f, without the
European eel rows, which come from read alignments). Input: NCBI's gene-level TPM for the RNA-seq runs in its RefSeq annotation
releases (about 64 MB). Whole embryos, whole animals, gonads of unstated sex, fin regeneration and
samples that mix several tissues are left out.
Output: out/expr/other_teleosts.tsv"""
import os, re, urllib.request
import pandas as pd
D, O = 'data/ncbi_expr', 'out/expr'; os.makedirs(D, exist_ok=True); os.makedirs(O, exist_ok=True)
B = 'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/'; G = ['flot1a', 'flot1b', 'flot2a', 'flot2b']
# species: annotation release, NCBI Gene IDs of flot1a, flot1b, flot2a, flot2b
SP = {'Astatotilapia calliptera': ('964/374/335/GCF_964374335.1_fAstCal68.1/GCF_964374335.1-RS_2026_02_', (113015113, 113032210, 113030224, 113036415)),
      'Gasterosteus aculeatus': ('964/276/395/GCF_964276395.1_fGasAcu3.hap1.1/GCF_964276395.1-RS_2025_12_', (120826874, 120810847, 120822621, 120816123)),
      'Oryzias latipes': ('053/564/925/GCF_053564925.1_Olatipes_Hd-rR_3.1/GCF_053564925.1-RS_2026_01_', (101155616, 101157726, 101169802, 101164911)),
      'Takifugu rubripes': ('901/000/725/GCF_901000725.3_fTakRub1.3/GCF_901000725.3_', (100049641, 100049640, 100049642, 100049643))}
SKIP = 'embryo', 'whole body', 'whole organism', 'egg clutch', 'regenerating', 'ontogeny', 'skeleton/tissue', 'axial tissue', 'hypothalamus', 'muscle, liver, kidney'
# the first word found in the sample label names the tissue, so the order matters
TISSUES = [('whole brain', 'brain'), ('pituitary', 'pituitary'), ('brain', 'brain'), ('kidney', 'kidney'), ('spleen', 'spleen'), ('spine', 'spine'), ('gill', 'gill'), ('liver', 'liver'), ('heart', 'heart'),
           ('muscle', 'muscle'), ('skin', 'skin'), ('eye', 'eye'), ('intestine', 'intestine'), ('gut', 'intestine'), ('ovary', 'ovary'), ('testis', 'testis'), ('testes', 'testis'), ('bone', 'bone'), ('fin', 'fin')]
def tissue(label):
    l = label.lower()
    if any(s in l for s in SKIP): return None
    return next((t for w, t in TISSUES if re.search(rf'(?<![a-z]){w}', l)), None)
out = []
for sp, (rel, ids) in SP.items():
    p = []
    for f in ('normalized_gene_expression_counts.txt.gz', 'rnaseq_runs.txt'):
        q = f"{D}/{sp.replace(' ', '_')}_{f}"; p.append(q)
        if not os.path.exists(q): urllib.request.urlretrieve(B + rel + f, q)
    T = pd.read_csv(p[0], sep='\t', low_memory=False).set_index('GeneID').loc[[f'GeneID:{i}' for i in ids]]
    R = pd.read_csv(p[1], sep='\t', dtype=str).rename(columns={'SRA run accession': 'run', 'Sample Name': 'sample', 'Bioproject Accession': 'study'})[['run', 'study', 'sample']]
    R['tissue'] = R['sample'].map(tissue); R = R[R.tissue.notna()]; R[G] = T[R.run].astype(float).T.values; R.insert(0, 'species', sp); out.append(R)
A = pd.concat(out); A['unit'] = 'TPM'; A['flot1a_share'] = (A.flot1a / (A.flot1a + A.flot1b)).round(3); A['flot2b_share'] = (A.flot2b / (A.flot2a + A.flot2b)).round(3)
A[['species', 'run', 'study', 'tissue', 'sample'] + G + ['unit', 'flot1a_share', 'flot2b_share']].to_csv(f'{O}/other_teleosts.tsv', sep='\t', index=False); print(A.groupby(['species', 'tissue']).size().to_string())