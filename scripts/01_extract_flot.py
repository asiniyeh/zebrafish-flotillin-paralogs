"""Extract flotillin genes from RefSeq GFF + proteomes (longest isoform per gene).
Also records chromosome/position and the 10 flanking genes on each side for synteny."""
import gzip, re, sys, csv, os
from collections import defaultdict

REF = "./data/ref"
OUT = "./out"
os.makedirs(OUT, exist_ok=True)
species = [l.split()[0] for l in open(f"{REF}/assemblies.tsv")]
FLANK = 10

def attrs(s):
    return dict(kv.split("=", 1) for kv in s.strip().split(";") if "=" in kv)

rows, flank_rows = [], []
fasta = open(f"{OUT}/flot_ref_proteins.faa", "w")
for sp in species:
    genes = {}          # gene_id -> (seqid, start, end, strand, name, desc)
    order = defaultdict(list)
    prot_of = defaultdict(set)  # gene name -> protein ids
    prod = {}
    chrom_name = {}
    with gzip.open(f"{REF}/{sp}.genomic.gff.gz", "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            a = attrs(p[8])
            if p[2] == "region" and ("chromosome" in a or "linkage-group" in a):
                chrom_name[p[0]] = a.get("chromosome", a.get("linkage-group"))
            if p[2] == "gene" and a.get("gene_biotype") == "protein_coding":
                g = a.get("Name", a.get("gene"))
                genes[g] = (p[0], int(p[3]), int(p[4]), p[6], a.get("description", ""))
                order[p[0]].append((int(p[3]), g))
            elif p[2] == "CDS" and "protein_id" in a:
                g = a.get("gene")
                prot_of[g].add(a["protein_id"])
                prod[a["protein_id"]] = a.get("product", "")
    # flotillin genes: product says flotillin (excludes flotillin-like SPFH relatives only if named otherwise)
    blast_hits = {l.split("\t")[2].split("|")[-1] if "|" in l.split("\t")[2] else l.split("\t")[2]
                  for l in open(f"{OUT}/blast_hs_vs_proteomes.tsv") if l.startswith(sp + "\t")}
    flot_genes = sorted({g for g, ps in prot_of.items() if g in genes and (
        any(re.search(r"flotillin|reggie", prod[p], re.I) for p in ps) or ps & blast_hits)})
    # load proteins
    need = {p for g in flot_genes for p in prot_of[g]}
    seqs, cur = {}, None
    with gzip.open(f"{REF}/{sp}.protein.faa.gz", "rt") as f:
        for line in f:
            if line.startswith(">"):
                pid = line[1:].split()[0]
                cur = pid if pid in need else None
                if cur:
                    seqs[cur] = []
            elif cur:
                seqs[cur].append(line.strip())
    seqs = {k: "".join(v) for k, v in seqs.items()}
    for v in order.values():
        v.sort()
    for g in flot_genes:
        best = max((p for p in prot_of[g] if p in seqs), key=lambda p: len(seqs[p]))
        seqid, s, e, strand, desc = genes[g]
        chrom = chrom_name.get(seqid, seqid)
        rows.append(dict(species=sp, gene=g, protein=best, length=len(seqs[best]), seqid=seqid,
                         chrom=chrom, start=s, end=e, strand=strand, n_isoforms=len(prot_of[g]),
                         description=desc, product=prod[best]))
        fasta.write(f">{sp}|{g}|{best}\n{seqs[best]}\n")
        lst = [x[1] for x in order[seqid]]
        i = lst.index(g)
        for off in range(-FLANK, FLANK + 1):
            j = i + off
            if 0 <= j < len(lst) and off != 0:
                fg = lst[j]
                flank_rows.append(dict(species=sp, focal=g, offset=off, gene=fg, desc=genes[fg][4]))
    print(sp, len(flot_genes), flot_genes, file=sys.stderr)
fasta.close()
for name, data in [("flot_ref_genes.tsv", rows), ("flot_ref_flanks.tsv", flank_rows)]:
    with open(f"{OUT}/{name}", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(data[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(data)
