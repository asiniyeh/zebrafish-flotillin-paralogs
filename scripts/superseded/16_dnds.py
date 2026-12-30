"""Codon-based branch models (PAML codeml) for the flot1 and flot2 paralog pairs (review response).
For each family: teleost a and b copies (7 teleosts + arowana + eel) with gar and bichir as outgroups.
Tree = the ML tree under the teleost-duplication constraint (out/phylo2/con_tgd.treefile), pruned.
Models: M0 (one omega), two-ratio (b clade foreground), three-ratio (a clade, b clade, background).
Codon alignment = protein alignment (MAFFT L-INS-i) back-translated to the RefSeq CDS."""
import gzip, re, os, subprocess, glob
from Bio import SeqIO, Phylo
from Bio.Seq import Seq
from scipy.stats import chi2
OUT = "out/dnds"; os.makedirs(OUT, exist_ok=True)
ab2sp = {"Drer": "Danio_rerio", "Olat": "Oryzias_latipes", "Trub": "Takifugu_rubripes", "Gacu": "Gasterosteus_aculeatus",
         "Onil": "Oreochromis_niloticus", "Acal": "Astatotilapia_calliptera", "Pmar": "Pelmatolapia_mariae",
         "Locu": "Lepisosteus_oculatus", "Psen": "Polypterus_senegalus", "Sfor": "Scleropages_formosus", "Aang": "Anguilla_anguilla"}
FAM = {
 "flot2": {"a": ["Pmar_LOC134637856", "Olat_LOC101169802", "Trub_LOC100049642", "Drer_flot2a", "Onil_LOC100700865",
                 "Acal_LOC113030224", "Gacu_LOC120822621", "Sfor_LOC108936250", "Aang_LOC118234910"],
           "b": ["Pmar_LOC134640936", "Acal_LOC113036415", "Onil_LOC100710678", "Olat_LOC101164911", "Trub_LOC100049643",
                 "Gacu_LOC120816123", "Drer_flot2b", "Sfor_LOC108938262", "Aang_LOC118209272"],
           "out": ["Locu_LOC102694252", "Psen_LOC120531427"]},
 "flot1": {"a": ["Pmar_flot1a", "Acal_flot1a", "Onil_flot1a", "Trub_LOC100049641", "Gacu_LOC120826874", "Olat_flot1a",
                 "Drer_flot1a", "Aang_flot1a", "Sfor_LOC108926584"],
           "b": ["Pmar_flot1b", "Acal_flot1b", "Onil_flot1b", "Olat_flot1b", "Trub_flot1b", "Gacu_flot1b", "Drer_flot1b",
                 "Sfor_flot1b", "Aang_flot1b"],
           "out": ["Locu_LOC138242980", "Psen_LOC120539666"]}}
prot = {r.id: str(r.seq) for r in SeqIO.parse("out/phylo2/flot_ext.faa", "fasta")}
full = lambda p: [k for k in prot if k.startswith(p + "_")][0]
pid_of = lambda k: re.search(r"([XN]P_\d+_\d+)$", k).group(1).rsplit("_", 1)[0] + "." + k.rsplit("_", 1)[1]
# collect CDS
need = {}
for f in FAM.values():
    for p in f["a"] + f["b"] + f["out"]:
        k = full(p); need.setdefault(ab2sp[k[:4]], {})[pid_of(k)] = k
cds = {}
for sp, ids in need.items():
    with gzip.open(f"data/cds/{sp}.cds.fna.gz", "rt") as fh:
        for r in SeqIO.parse(fh, "fasta"):
            m = re.search(r"\[protein_id=([^\]]+)\]", r.description)
            if m and m.group(1) in ids: cds[ids[m.group(1)]] = str(r.seq).upper()
tree_all = Phylo.read("out/phylo2/con_tgd.treefile", "newick")
lnl = lambda f: float(re.search(r"lnL\(ntime:\s*\d+\s+np:\s*(\d+)\):\s+(-?[\d.]+)", open(f).read()).group(2))
npar = lambda f: int(re.search(r"lnL\(ntime:\s*\d+\s+np:\s*(\d+)\)", open(f).read()).group(1))
omegas = lambda f: re.findall(r"w \(dN/dS\) for branches:\s+([\d.\s]+)", open(f).read()) or re.findall(r"omega \(dN/dS\) =\s+([\d.]+)", open(f).read())
rows = []
for fam, f in FAM.items():
    keys = [full(p) for p in f["a"] + f["b"] + f["out"]]
    d = f"{OUT}/{fam}"; os.makedirs(d, exist_ok=True)
    tr_ = {k: str(Seq(cds[k][:len(cds[k]) // 3 * 3]).translate()).rstrip("*") for k in keys}
    for k in keys:
        if tr_[k] != prot[k]:
            mm = sum(x != y for x, y in zip(tr_[k], prot[k])) + abs(len(tr_[k]) - len(prot[k]))
            print(f"note: {k} genomic CDS translation differs from RefSeq protein at {mm} positions; CDS translation used")
    with open(f"{d}/prot.faa", "w") as o:
        for k in keys: o.write(f">{k}\n{tr_[k]}\n")
    aln = subprocess.run(["mafft", "--localpair", "--maxiterate", "1000", "--quiet", f"{d}/prot.faa"], capture_output=True, text=True, check=True).stdout
    pa = {r.id: str(r.seq) for r in SeqIO.parse(__import__("io").StringIO(aln), "fasta")}
    ca = {}
    for k, s in pa.items():
        c = cds[k]
        i, out = 0, []
        for aa in s:
            if aa == "-": out.append("---")
            else: out.append(c[3 * i:3 * i + 3]); i += 1
        ca[k] = "".join(out)
    cols = [j for j in range(0, len(next(iter(ca.values()))), 3) if all(ca[k][j:j + 3] != "---" for k in ca)]  # complete codons only
    with open(f"{d}/codon.phy", "w") as o:
        o.write(f" {len(ca)} {3 * len(cols)}\n")
        for k, s in ca.items(): o.write(f"{k}  {''.join(s[j:j + 3] for j in cols)}\n")
    t = Phylo.read("out/phylo2/con_tgd.treefile", "newick")
    for leaf in [x.name for x in t.get_terminals() if x.name not in keys]: t.prune(leaf)
    t.root_with_outgroup(full(f["out"][1]))
    for c in t.find_clades(): c.branch_length = None; c.confidence = None
    base = t.format("newick").strip().replace(":0.00000", "")
    ca_a = t.common_ancestor([full(p) for p in f["a"]]); ca_b = t.common_ancestor([full(p) for p in f["b"]])
    mono = {g: set(x.name for x in c.get_terminals()) == set(full(p) for p in f[g]) for g, c in (("a", ca_a), ("b", ca_b))}
    def lab(cl, tag):
        for c in cl.find_clades(): c.name = (c.name or "") + tag
    t2 = Phylo.read(__import__("io").StringIO(base), "newick"); t2.root_with_outgroup(full(f["out"][1]))
    lab(t2.common_ancestor([full(p) for p in f["b"]]), " #1")
    t3 = Phylo.read(__import__("io").StringIO(base), "newick"); t3.root_with_outgroup(full(f["out"][1]))
    lab(t3.common_ancestor([full(p) for p in f["a"]]), " #1"); lab(t3.common_ancestor([full(p) for p in f["b"]]), " #2")
    res = {}
    for name, tr, model in (("M0", base, 0), ("two_ratio_b", t2.format("newick"), 2), ("three_ratio", t3.format("newick"), 2)):
        tr = re.sub(r":[\d.e-]+", "", tr).replace("'", "")
        md = f"{d}/{name}"; os.makedirs(md, exist_ok=True)
        open(f"{md}/tree.nwk", "w").write(tr)
        open(f"{md}/codeml.ctl", "w").write(f"seqfile = ../codon.phy\ntreefile = tree.nwk\noutfile = out.txt\nnoisy = 0\nverbose = 0\nrunmode = 0\nseqtype = 1\nCodonFreq = 2\nclock = 0\nmodel = {model}\nNSsites = 0\nicode = 0\nfix_kappa = 0\nkappa = 2\nfix_omega = 0\nomega = 0.2\ncleandata = 1\n")
        subprocess.run(["codeml", "codeml.ctl"], cwd=md, capture_output=True, check=True)
        res[name] = (lnl(f"{md}/out.txt"), npar(f"{md}/out.txt"), omegas(f"{md}/out.txt"))
    lrt2 = 2 * (res["two_ratio_b"][0] - res["M0"][0]); lrt3 = 2 * (res["three_ratio"][0] - res["M0"][0])
    lrt32 = 2 * (res["three_ratio"][0] - res["two_ratio_b"][0])
    rows.append(dict(family=fam, codons=len(cols), a_monophyletic=mono["a"], b_monophyletic=mono["b"],
                     lnL_M0=res["M0"][0], omega_M0=res["M0"][2][0].split()[0] if res["M0"][2] else "",
                     omegas_two_ratio_bg_b=" ".join(res["two_ratio_b"][2][0].split()) if res["two_ratio_b"][2] else "",
                     omegas_three_ratio_bg_a_b=" ".join(res["three_ratio"][2][0].split()) if res["three_ratio"][2] else "",
                     LRT_two_vs_M0=lrt2, p_two_vs_M0=chi2.sf(lrt2, 1), LRT_three_vs_two=lrt32, p_three_vs_two=chi2.sf(lrt32, 1),
                     LRT_three_vs_M0=lrt3, p_three_vs_M0=chi2.sf(lrt3, 2)))
import csv
with open(f"{OUT}/branch_models.tsv", "w") as o:
    w = csv.DictWriter(o, fieldnames=rows[0].keys(), delimiter="\t"); w.writeheader(); w.writerows(rows)
for r in rows: print(r)
