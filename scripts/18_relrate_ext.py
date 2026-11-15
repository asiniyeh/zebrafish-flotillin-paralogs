"""Tajima relative-rate tests for all nine teleosts (adds arowana and eel), outgroup spotted gar,
with Benjamini-Hochberg correction across all 18 tests (review response). Output: out/relative_rate_tajima_ext.tsv"""
from Bio import AlignIO
from scipy.stats import chi2, binomtest
from scipy.stats import false_discovery_control
import csv
aln = {r.id: str(r.seq) for r in AlignIO.read("out/phylo2/flot_ext.aln", "fasta")}
k = lambda p: [x for x in aln if x.startswith(p + "_")][0]
F2 = dict(zip(["Pmar","Olat","Trub","Drer","Onil","Acal","Gacu","Sfor","Aang"],
  zip(["Pmar_LOC134637856","Olat_LOC101169802","Trub_LOC100049642","Drer_flot2a","Onil_LOC100700865","Acal_LOC113030224","Gacu_LOC120822621","Sfor_LOC108936250","Aang_LOC118234910"],
      ["Pmar_LOC134640936","Olat_LOC101164911","Trub_LOC100049643","Drer_flot2b","Onil_LOC100710678","Acal_LOC113036415","Gacu_LOC120816123","Sfor_LOC108938262","Aang_LOC118209272"])))
F1 = dict(zip(["Pmar","Olat","Trub","Drer","Onil","Acal","Gacu","Sfor","Aang"],
  zip(["Pmar_flot1a","Olat_flot1a","Trub_LOC100049641","Drer_flot1a","Onil_flot1a","Acal_flot1a","Gacu_LOC120826874","Sfor_LOC108926584","Aang_flot1a"],
      ["Pmar_flot1b","Olat_flot1b","Trub_flot1b","Drer_flot1b","Onil_flot1b","Acal_flot1b","Gacu_flot1b","Sfor_flot1b","Aang_flot1b"])))
out = {"flot2": aln[k("Locu_LOC102694252")], "flot1": aln[k("Locu_LOC138242980")]}
rows = []
for fam, D in (("flot1", F1), ("flot2", F2)):
    g = out[fam]
    for sp, (a, b) in D.items():
        sa, sb = aln[k(a)], aln[k(b)]
        ma = sum(1 for x, y, z in zip(sa, sb, g) if "-" not in (x, y, z) and x != z and y == z)
        mb = sum(1 for x, y, z in zip(sa, sb, g) if "-" not in (x, y, z) and y != z and x == z)
        c = (ma - mb) ** 2 / (ma + mb) if ma + mb else 0
        rows.append(dict(species=sp, pair=f"{fam}a_vs_{fam}b", m_a=ma, m_b=mb, chi2=round(c, 2), p=chi2.sf(c, 1), faster=f"{fam}{'a' if ma > mb else 'b'}"))
q = false_discovery_control([r["p"] for r in rows], method="bh")
for r, qq in zip(rows, q): r["p"] = float(f"{r['p']:.3g}"); r["q_BH_18tests"] = float(f"{qq:.3g}")
with open("out/relative_rate_tajima_ext.tsv", "w") as o:
    w = csv.DictWriter(o, fieldnames=rows[0].keys(), delimiter="\t"); w.writeheader(); w.writerows(rows)
for r in rows: print(r)
for fam in ("flot1", "flot2"):
    rr = [r for r in rows if r["pair"].startswith(fam)]
    nb = sum(r["faster"].endswith("b") for r in rr)
    print(fam, "b faster in", nb, "of", len(rr), "sign test P", round(binomtest(nb, len(rr)).pvalue, 3), "q<0.05:", sum(r["q_BH_18tests"] < 0.05 for r in rr))
