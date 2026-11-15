"""Can short reads tell the zebrafish flotillin paralogs apart? (review response)
For each RefSeq transcript (NM and the longest XM): CDS and 3'UTR lengths; pairwise identity of paralog CDS
(codon alignment) and 3'UTRs (global alignment); share of 50-mers in each region that also occur exactly in the
paralog (a proxy for reads that could multi-map). Output: out/paralog_sequence_distinctness.tsv"""
import gzip, re, csv
from Bio import SeqIO
from Bio.Seq import Seq
from Bio import Align
prot = {r.id: str(r.seq) for r in SeqIO.parse("out/phylo2/flot_ext.faa", "fasta")}
P = {"flot1a": [k for k in prot if k.startswith("Drer_flot1a_")][0], "flot1b": [k for k in prot if k.startswith("Drer_flot1b_")][0],
     "flot2a": [k for k in prot if k.startswith("Drer_flot2a_")][0], "flot2b": [k for k in prot if k.startswith("Drer_flot2b_")][0]}
TX = {"flot1a": ["NM_130913.1", "XM_087294630.1"], "flot1b": ["NM_201456.1", "XM_087285063.1", "XM_087285064.1", "XM_087285065.1", "XM_087285066.1"],
      "flot2a": ["NM_213075.2", "XM_087251179.1", "XM_087251181.1", "XM_087251182.1"], "flot2b": ["NM_200639.1"]}
want = {t: g for g, ts in TX.items() for t in ts}
rna = {}
with gzip.open("data/ref/Danio_rerio.rna.fna.gz", "rt") as f:
    for r in SeqIO.parse(f, "fasta"):
        if r.id in want: rna[r.id] = str(r.seq).upper()
def split(seq):
    best = (0, 0, 0)
    for fr in range(3):
        aa = str(Seq(seq[fr:len(seq) - (len(seq) - fr) % 3]).translate())
        pos = 0
        for orf in aa.split("*"):
            m = orf.find("M")
            if m >= 0 and len(orf) - m > best[0]:
                best = (len(orf) - m, fr + 3 * (pos + m), fr + 3 * (pos + len(orf)) + 3)
            pos += len(orf) + 1
    _, s, e = best
    return seq[:s], seq[s:e], seq[e:]
reg = {}
rows = []
for t, s in rna.items():
    u5, cds, u3 = split(s)
    reg[t] = {"CDS": cds, "3UTR": u3}
    rows.append(dict(gene=want[t], transcript=t, length=len(s), cds_len=len(cds), utr3_len=len(u3)))
# representative transcript per gene = longest 3'UTR
rep = {g: max(ts, key=lambda t: len(reg[t]["3UTR"]) if t in reg else -1) for g, ts in TX.items()}
al = Align.PairwiseAligner(mode="global", match_score=1, mismatch_score=-1, open_gap_score=-2, extend_gap_score=-0.5)
def ident(a, b):
    if not a or not b: return float("nan"), 0
    x = al.align(a, b)[0]
    m = sum(1 for i, j in zip(*x) if i == j and i != "-"); l = sum(1 for i, j in zip(*x) if i != "-" and j != "-")
    return round(100 * m / l, 1) if l else float("nan"), l
def kshare(a, b, k=50):
    ka = {a[i:i + k] for i in range(len(a) - k + 1)}; kb = {b[i:i + k] for i in range(len(b) - k + 1)}
    return round(100 * len(ka & kb) / len(ka), 2) if ka else float("nan")
pair_rows = []
for x, y in (("flot1a", "flot1b"), ("flot2a", "flot2b")):
    for region in ("CDS", "3UTR"):
        a, b = reg[rep[x]][region], reg[rep[y]][region]
        pid, alen = ident(a, b)
        pair_rows.append(dict(pair=f"{x}/{y}", region=region, len_a=len(a), len_b=len(b), aligned_positions=alen, identity_pct=pid,
                              pct_50mers_a_shared=kshare(a, b), pct_50mers_b_shared=kshare(b, a)))
with open("out/paralog_transcripts.tsv", "w") as o:
    w = csv.DictWriter(o, fieldnames=rows[0].keys(), delimiter="\t"); w.writeheader(); w.writerows(rows)
with open("out/paralog_sequence_distinctness.tsv", "w") as o:
    w = csv.DictWriter(o, fieldnames=pair_rows[0].keys(), delimiter="\t"); w.writeheader(); w.writerows(pair_rows)
for r in rows: print(r)
print("representative:", rep)
for r in pair_rows: print(r)
