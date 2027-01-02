"""H3K4me3 and H3K27ac peaks at the zebrafish flotillin genes in ten adult tissues (Table S8l). Merged peak calls of the
submitters of GSE134055 (GRCz10). Promoter peak: within 1 kb of the annotated start of the RefSeq gene; other peaks: within
10 kb of the gene. Gene positions on GRCz10 come from NCBI's RefSeq annotation of that assembly. Output: out/expr/histone_peaks.tsv"""
import gzip, os, urllib.request
D, O = 'data/chip', 'out/expr'; os.makedirs(D, exist_ok=True); os.makedirs(O, exist_ok=True)
IDS = dict(flot1a='561345', flot1b='245697', flot2a='245698', flot2b='393612')
TIS = ['Brain', 'Colon', 'Heart', 'Intestine', 'Kidney', 'Liver', 'Muscle', 'Skin', 'Spleen', 'Testis']
p = f'{D}/GRCz10_feature_table.txt.gz'
if not os.path.exists(p): urllib.request.urlretrieve('https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/002/035/GCF_000002035.5_GRCz10/GCF_000002035.5_GRCz10_feature_table.txt.gz', p)
G = {}
with gzip.open(p, 'rt') as f:
    head = next(f).lstrip('# ').rstrip('\n').split('\t')
    for l in f:
        r = dict(zip(head, l.rstrip('\n').split('\t')))
        if r['feature'] == 'gene' and r['GeneID'] in IDS.values() and r['seq_type'] == 'chromosome':
            lo, hi = int(r['start']), int(r['end']); G[next(g for g, i in IDS.items() if i == r['GeneID'])] = (r['chromosome'], lo, hi, lo if r['strand'] == '+' else hi)
G = {g: G[g] for g in IDS}
print(G); rows = []
for mark in ('H3K4me3', 'H3K27ac'):
    for t in TIS:
        f = f'GSE134055_YueLab-ChIP-seq-{t}_{mark}_merged.narrowPeak.gz'
        if not os.path.exists(f'{D}/{f}'): urllib.request.urlretrieve('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE134nnn/GSE134055/suppl/' + f, f'{D}/{f}')
        P = [l.rstrip('\n').split('\t') for l in gzip.open(f'{D}/{f}', 'rt') if l.strip()]
        for g, (c, lo, hi, tss) in G.items():
            q = [(int(x[1]), int(x[2]), float(x[6])) for x in P if x[0].replace('chr', '') == c]
            pro = [x for x in q if x[0] <= tss + 1000 and x[1] >= tss - 1000]
            oth = [x for x in q if x not in pro and x[0] <= hi + 10000 and x[1] >= lo - 10000]
            rows.append([mark, t, g, len(P), round(max((x[2] for x in pro), default=0), 2), len(oth), '; '.join(f'{a}-{b}({e:.1f})' for a, b, e in oth)])
with open(f'{O}/histone_peaks.tsv', 'w') as f:
    f.write('mark\ttissue\tgene\tpeaks_in_tissue\tpromoter_peak_fold\tother_peaks_within_10kb\tpositions\n'); f.writelines('\t'.join(map(str, r)) + '\n' for r in rows)