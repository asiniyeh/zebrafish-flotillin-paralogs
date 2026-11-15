#!/usr/bin/env bash
# Extended phylogeny (20 species, 61 proteins) and topology tests. Run after 15_outgroups.py, from the repo root.
set -euo pipefail
cd out/phylo2
mafft --localpair --maxiterate 1000 --quiet flot_ext.faa > flot_ext.aln
clipkit flot_ext.aln -o flot_ext.trim.aln
iqtree2 -s flot_ext.trim.aln -m LG+R4 -B 1000 -alrt 1000 -T 2 --prefix ext_ml -seed 20261115
python3 - <<'PY'
from Bio import Phylo
t = Phylo.read('ext_ml.treefile', 'newick'); n = [c.name for c in t.get_terminals()]
tele = ('Pmar','Olat','Trub','Drer','Onil','Acal','Gacu','Sfor','Aang')
hs2 = [x for x in n if x.startswith('Hsap_FLOT2')][0]; hs1 = [x for x in n if x.startswith('Hsap_FLOT1')][0]
t.root_with_outgroup([x for x in n if x.startswith('Dmel_Flo1')][0])
fam = {x: (2 if t.distance(x, hs2) < t.distance(x, hs1) else 1) for x in n}
T2 = [x for x in n if x.startswith(tele) and fam[x] == 2]; T1 = [x for x in n if x.startswith(tele) and fam[x] == 1]
g2 = [x for x in n if x.startswith('Locu') and fam[x] == 2][0]; g1 = [x for x in n if x.startswith('Locu') and fam[x] == 1][0]
open('c_both.nwk', 'w').write(f"(({','.join(T2)}),{g2},({','.join(T1)}),{g1});\n")
PY
python3 - <<'PY'
import re
src = open('../../scripts/16_dnds.py').read()
FAM = eval(re.search(r"FAM = (\{.*?\n\})", src, re.S).group(1))
names = [l[1:].strip() for l in open('flot_ext.faa') if l.startswith('>')]
full = lambda p: [k for k in names if k.startswith(p + '_')][0]
f2, f1 = FAM['flot2'], FAM['flot1']
j = lambda ps: ','.join(map(full, ps))
open('c_tgd.nwk', 'w').write(f"((({j(f2['a'])}),({j(f2['b'])})),{full(f2['out'][0])},(({j(f1['a'])}),({j(f1['b'])})),{full(f1['out'][0])});\n")
PY
for c in both tgd; do iqtree2 -s flot_ext.trim.aln -m LG+R4 -g c_$c.nwk -T 2 --prefix con_$c -seed 20261115 -quiet; done
cat ext_ml.treefile con_both.treefile con_tgd.treefile > cand2.trees
iqtree2 -s flot_ext.trim.aln -m LG+R4 -z cand2.trees -n 0 -zb 10000 -au -T 2 --prefix au2 -seed 20261115 -quiet
