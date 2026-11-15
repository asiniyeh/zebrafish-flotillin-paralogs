"""Conserved synteny with a background expectation (review response).
For a zebrafish gene g with a human namesake G: count genes shared (by symbol, lower-case, teleost a/b suffix
collapsed) between the 30 protein-coding genes on each side of g and of G. The four flotillins are compared
with 2,000 random zebrafish genes that have a human namesake. Same for spotted gar where gar uses gene symbols.
Output: out/synteny_null.tsv"""
import gzip, re, random, collections
import numpy as np
W = 30
def load(sp):
    order = collections.defaultdict(list)
    with gzip.open(f"data/ref/{sp}.genomic.gff.gz", "rt") as f:
        for line in f:
            if line.startswith("#"): continue
            p = line.split("\t")
            if len(p) < 9 or p[2] != "gene" or "gene_biotype=protein_coding" not in p[8]: continue
            nm = re.search(r"Name=([^;]+)", p[8]).group(1)
            order[p[0]].append((int(p[3]), nm))
    pos = {}
    for s, v in order.items():
        v.sort(); names = [n for _, n in v]
        for i, n in enumerate(names): pos.setdefault(n, (s, i))
    return {s: [n for _, n in sorted(v)] for s, v in order.items()}, pos
norm = lambda n: None if re.match(r"^(LOC|si:|zgc:|im:|wu:|CR\d|BX\d)", n) else re.sub(r"(?<=[0-9a-z])[ab]$", "", n.lower()) if not n.lower().endswith(("ab",)) else n.lower()
def window(order, pos, g):
    s, i = pos[g]; v = order[s]
    return {norm(x) for x in v[max(0, i - W):i] + v[i + 1:i + 1 + W]} - {None}
zo, zp = load("Danio_rerio"); ho, hp = load("Homo_sapiens"); go, gp = load("Lepisosteus_oculatus")
hnames = {n.lower(): n for n in hp}; gnames = {n.lower(): n for n in gp}
def shared(zg, hg, o2, p2):
    return len(window(zo, zp, zg) & window(o2, p2, hg))
flot = {"flot1a": "FLOT1", "flot1b": "FLOT1", "flot2a": "FLOT2", "flot2b": "FLOT2"}
obs = {g: shared(g, h, ho, hp) for g, h in flot.items()}
# gar flotillins are LOC ids: locate by the protein table
import csv
garid = {r["gene"]: r["gene"] for r in csv.DictReader(open("out/flot_ref_genes.tsv"), delimiter="\t") if r["species"] == "Lepisosteus_oculatus"}
gfl = {"FLOT1": "LOC138242980", "FLOT2": "LOC102694252"}
obs_g = {g: (shared(g, gfl[h], go, gp) if gfl[h] in gp else None) for g, h in flot.items()}
cand = [g for g in zp if norm(g) and norm(g) in hnames and not g.startswith("flot")]
random.seed(20261115); smp = random.sample(cand, 2000)
null = np.array([shared(g, hnames[norm(g)], ho, hp) for g in smp])
candg = [g for g in smp if norm(g) in gnames]
nullg = np.array([shared(g, gnames[norm(g)], go, gp) for g in candg])
with open("out/synteny_null.tsv", "w") as o:
    o.write("gene\tshared_with_human\tnull_human_median\tnull_human_95th\tP_human\tshared_with_gar\tnull_gar_median\tnull_gar_95th\tP_gar\n")
    for g in flot:
        ph = (np.sum(null >= obs[g]) + 1) / (len(null) + 1)
        pg = (np.sum(nullg >= obs_g[g]) + 1) / (len(nullg) + 1) if obs_g[g] is not None else float("nan")
        o.write(f"{g}\t{obs[g]}\t{np.median(null)}\t{np.percentile(null, 95)}\t{ph:.3g}\t{obs_g[g]}\t{np.median(nullg)}\t{np.percentile(nullg, 95)}\t{pg:.3g}\n")
print(open("out/synteny_null.tsv").read())
print("null human: n", len(null), "mean", null.mean(), " gar: n", len(nullg), "mean", nullg.mean())
