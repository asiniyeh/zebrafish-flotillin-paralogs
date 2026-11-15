"""Where do flot2b-lineage amino-acid changes fall? (review response)
Domains on human FLOT2 (InterPro/SMART via GeneCards): band 7/SPFH domain 6-187; C-terminal flotillin
(coiled-coil, oligomerisation) region 188-428. Two counts:
 (1) per species: positions where copy b differs from gar while copy a matches gar (Tajima-style unique changes);
 (2) clade-level: positions where >=7 of 9 teleost b copies share a residue that differs from gar and from the
     majority residue of the a copies (and vice versa for a).
Output: out/flot2_domain_changes.tsv"""
from Bio import AlignIO
from collections import Counter
from scipy.stats import fisher_exact
import csv
aln = {r.id: str(r.seq) for r in AlignIO.read("out/phylo2/flot_ext.aln", "fasta")}
k = lambda p: [x for x in aln if x.startswith(p + "_")][0]
A = ["Pmar_LOC134637856", "Olat_LOC101169802", "Trub_LOC100049642", "Drer_flot2a", "Onil_LOC100700865", "Acal_LOC113030224", "Gacu_LOC120822621", "Sfor_LOC108936250", "Aang_LOC118234910"]
B = ["Pmar_LOC134640936", "Acal_LOC113036415", "Onil_LOC100710678", "Olat_LOC101164911", "Trub_LOC100049643", "Gacu_LOC120816123", "Drer_flot2b", "Sfor_LOC108938262", "Aang_LOC118209272"]
gar, hs = aln[k("Locu_LOC102694252")], aln[k("Hsap_FLOT2")]
hpos, n = [], 0
for c in hs:
    if c != "-": n += 1
    hpos.append(n if c != "-" else None)
dom = lambda p: None if p is None else ("SPFH/band 7 (6-187)" if 6 <= p <= 187 else ("flotillin C-terminal (188-428)" if p >= 188 else "N-terminus (1-5)"))
rows = []
# (1) per species, a and b from the same species
for a, b in zip(sorted(A), sorted(B, key=lambda x: x[:4])):
    pass
pairs = {x[:4]: (k(x), None) for x in A}
for x in B: pairs[x[:4]] = (pairs[x[:4]][0], k(x))
lens = Counter(dom(p) for p in range(1, 429))
for sp, (a, b) in pairs.items():
    ca, cb = Counter(), Counter()
    for i in range(len(gar)):
        g, sa, sb = gar[i], aln[a][i], aln[b][i]
        if "-" in (g, sa, sb) or hpos[i] is None: continue
        if sb != g and sa == g: cb[dom(hpos[i])] += 1
        if sa != g and sb == g: ca[dom(hpos[i])] += 1
    for d in ("SPFH/band 7 (6-187)", "flotillin C-terminal (188-428)"):
        rows.append(dict(level=sp, domain=d, domain_length=lens[d], changes_a=ca[d], changes_b=cb[d],
                         b_per_100aa=round(100 * cb[d] / lens[d], 2), a_per_100aa=round(100 * ca[d] / lens[d], 2)))
# (2) clade level
cla, clb = Counter(), Counter()
for i in range(len(gar)):
    if gar[i] == "-" or hpos[i] is None: continue
    ra = Counter(aln[k(x)][i] for x in A); rb = Counter(aln[k(x)][i] for x in B)
    ta, na = ra.most_common(1)[0]; tb, nb = rb.most_common(1)[0]
    if nb >= 7 and tb not in ("-", gar[i]) and tb != ta: clb[dom(hpos[i])] += 1
    if na >= 7 and ta not in ("-", gar[i]) and ta != tb: cla[dom(hpos[i])] += 1
for d in ("SPFH/band 7 (6-187)", "flotillin C-terminal (188-428)"):
    rows.append(dict(level="clade (>=7/9 copies)", domain=d, domain_length=lens[d], changes_a=cla[d], changes_b=clb[d],
                     b_per_100aa=round(100 * clb[d] / lens[d], 2), a_per_100aa=round(100 * cla[d] / lens[d], 2)))
# test: are zebrafish+all-species b changes enriched in one domain? pooled per-species counts vs domain length
tot = {d: sum(r["changes_b"] for r in rows if r["domain"] == d and not r["level"].startswith("clade")) for d in lens if d.startswith(("SPFH", "flot"))}
L = {d: lens[d] for d in tot}
ds = list(tot)
odds, p = fisher_exact([[tot[ds[0]], L[ds[0]] - 0], [tot[ds[1]], L[ds[1]]]])
with open("out/flot2_domain_changes.tsv", "w") as o:
    w = csv.DictWriter(o, fieldnames=rows[0].keys(), delimiter="\t"); w.writeheader(); w.writerows(rows)
for r in rows: print(r)
print("pooled b changes", tot, "lengths", L, "rate ratio SPFH/Cterm", round((tot[ds[0]] / L[ds[0]]) / (tot[ds[1]] / L[ds[1]]), 2), "Fisher P", p)
