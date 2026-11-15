"""Add five extra ray-finned fishes to the flotillin phylogeny (review response):
non-teleost actinopterygians bichir (Polypterus senegalus), reedfish (Erpetoichthys calabaricus) and
sterlet (Acipenser ruthenus), and early-branching teleosts Asian arowana (Scleropages formosus) and
European eel (Anguilla anguilla). Flotillins = proteins hitting human FLOT1/FLOT2 by BLASTP (E < 1e-30),
longest isoform per gene, >= 300 aa. Writes out/phylo2/flot_ext.faa (old 45 + new) and id table."""
import gzip, os, re, subprocess, collections
REF = "data/ref"; OUT = "out/phylo2"; os.makedirs(OUT, exist_ok=True)
NEW = {"Polypterus_senegalus": "Psen", "Erpetoichthys_calabaricus": "Ecal", "Acipenser_ruthenus": "Arut",
       "Scleropages_formosus": "Sfor", "Anguilla_anguilla": "Aang"}

def attrs(s):
    return dict(kv.split("=", 1) for kv in s.strip().split(";") if "=" in kv)

rows = []
with open(f"{OUT}/flot_ext.faa", "w") as fo:
    fo.write(open("out/phylo/flot_dr.faa").read())
    for sp, ab in NEW.items():
        faa = f"{OUT}/{ab}.faa"
        subprocess.run(f"zcat {REF}/{sp}.protein.faa.gz > {faa}", shell=True, check=True)
        subprocess.run(["makeblastdb", "-in", faa, "-dbtype", "prot", "-out", f"{OUT}/{ab}"], check=True, capture_output=True)
        res = subprocess.run(["blastp", "-query", "out/query_hs.faa", "-db", f"{OUT}/{ab}", "-evalue", "1e-30",
                              "-outfmt", "6 qseqid sseqid evalue bitscore", "-max_target_seqs", "200"],
                             check=True, capture_output=True, text=True).stdout
        hits = {l.split("\t")[1] for l in res.splitlines()}
        gene_of, chrom, loc = {}, {}, {}
        with gzip.open(f"{REF}/{sp}.genomic.gff.gz", "rt") as f:
            for line in f:
                if line.startswith("#"): continue
                p = line.split("\t")
                if len(p) < 9: continue
                if p[2] == "CDS":
                    a = attrs(p[8])
                    if a.get("protein_id") in hits:
                        gene_of[a["protein_id"]] = a.get("gene"); loc[a["protein_id"]] = (p[0], p[3])
        seqs, cur = {}, None
        for line in open(faa):
            if line.startswith(">"):
                cur = line[1:].split()[0]; seqs[cur] = [] if cur in hits else None
                if seqs[cur] is None: cur = None
            elif cur: seqs[cur].append(line.strip())
        seqs = {k: "".join(v) for k, v in seqs.items() if v is not None}
        best = {}
        for pid, s in seqs.items():
            g = gene_of.get(pid, pid)
            if g not in best or len(s) > len(seqs[best[g]]): best[g] = pid
        for g, pid in sorted(best.items()):
            s = seqs[pid]
            if len(s) < 300: continue
            name = f"{ab}_{g}_{pid.replace('.', '_')}"
            fo.write(f">{name}\n" + "\n".join(s[i:i + 60] for i in range(0, len(s), 60)) + "\n")
            rows.append((name, sp, g, pid, len(s), *loc.get(pid, ("", ""))))
with open(f"{OUT}/new_species_flot.tsv", "w") as f:
    f.write("id\tspecies\tgene\tprotein\tlength\tseqid\tcds_start\n")
    for r in rows: f.write("\t".join(map(str, r)) + "\n")
for r in rows: print(r)
