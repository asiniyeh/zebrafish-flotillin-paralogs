#!/usr/bin/env bash
# Downloads all public inputs into ./data (run from the repository root). ~3 GB streamed; ~0.6 GB kept.
set -euo pipefail
mkdir -p data/ref data/expr/{adult,onc,ont,daniocell}
N=https://ftp.ncbi.nlm.nih.gov
declare -A SP=( [Oreochromis_niloticus]=vertebrate_other [Astatotilapia_calliptera]=vertebrate_other [Pelmatolapia_mariae]=vertebrate_other
 [Oryzias_latipes]=vertebrate_other [Gasterosteus_aculeatus]=vertebrate_other [Takifugu_rubripes]=vertebrate_other [Danio_rerio]=vertebrate_other
 [Lepisosteus_oculatus]=vertebrate_other [Latimeria_chalumnae]=vertebrate_other [Xenopus_tropicalis]=vertebrate_other [Gallus_gallus]=vertebrate_other
 [Homo_sapiens]=vertebrate_mammalian [Mus_musculus]=vertebrate_mammalian [Branchiostoma_floridae]=invertebrate [Drosophila_melanogaster]=invertebrate )
: > data/ref/assemblies.tsv
for s in "${!SP[@]}"; do
  base=$N/genomes/refseq/${SP[$s]}/$s/latest_assembly_versions
  a=$(curl -s $base/ | grep -oE 'GCF_[0-9.]+_[^/"]+' | sort -u | tail -1); echo "$s $a" >> data/ref/assemblies.tsv
  for ext in protein.faa.gz genomic.gff.gz; do curl -s -o data/ref/$s.$ext $base/$a/${a}_$ext; done
done
G=$N/geo/series
for f in $(curl -s $G/GSE134nnn/GSE134055/suppl/ | grep -oE 'GSE134055_YueLab-RNA-seq-[A-Za-z]+_merged.TPM.txt.gz' | sort -u); do curl -s -o data/expr/adult/$f $G/GSE134nnn/GSE134055/suppl/$f; done
curl -s -o data/expr/onc/counts.csv.gz $G/GSE289nnn/GSE289140/suppl/GSE289140_filtered_BEcorrected_counts.csv.gz
for t in 6hpi 12hpi 24hpi; do curl -s -o data/expr/ont/GSE171426_${t}_total_count.txt.gz $G/GSE171nnn/GSE171426/suppl/GSE171426_${t}_total_count.txt.gz; done
for f in counts_cols_cells.txt.gz counts_rows_genes.txt.gz metadata.tsv.gz; do curl -s -o data/expr/daniocell/$f $G/GSE223nnn/GSE223922/suppl/GSE223922_Sur2023_$f; done
# stream the 2.5 GB matrix, keeping only flot1a/flot1b/flot2a/flot2b (rows 8424-8427; checked in 11_daniocell.py)
curl -s $G/GSE223nnn/GSE223922/suppl/GSE223922_Sur2023_counts.mtx.gz | zcat | \
  awk 'NR<=3 && /^%/ {print; next} !h {print; h=1; next} $1>=8424 && $1<=8427' > data/expr/daniocell/flot_counts.mtx
printf "flot1a\tENSDARG00000001710\t561345\nflot1b\tENSDARG00000037998\t245697\nflot2a\tENSDARG00000004830\t245698\nflot2b\tENSDARG00000069774\t393612\n" > data/expr/flot_ids.tsv
echo done
# ---- added in revision ----
# five more ray-finned fishes (outgroups and early-branching teleosts)
for x in "Polypterus_senegalus GCF_016835505.1_ASM1683550v1" "Erpetoichthys_calabaricus GCF_900747795.2_fErpCal1.3" \
         "Acipenser_ruthenus GCF_902713425.1_fAciRut3.2_maternal_haplotype" "Scleropages_formosus GCF_900964775.1_fSclFor1.1" \
         "Anguilla_anguilla GCF_013347855.1_fAngAng1.pri"; do
  set -- $x; for ext in protein.faa.gz genomic.gff.gz; do curl -s -o data/ref/$1.$ext $N/genomes/refseq/vertebrate_other/$1/latest_assembly_versions/$2/$2_$ext; done
done
# CDS for codon models; zebrafish transcripts for paralog distinctness
mkdir -p data/cds
cds(){ a=$2; curl -s -o data/cds/$1.cds.fna.gz "$N/genomes/all/${a:0:3}/${a:4:3}/${a:7:3}/${a:10:3}/$a/${a}_cds_from_genomic.fna.gz"; }
while read s a; do case $s in Danio_rerio|Oryzias_latipes|Gasterosteus_aculeatus|Takifugu_rubripes|Oreochromis_niloticus|Astatotilapia_calliptera|Pelmatolapia_mariae|Lepisosteus_oculatus) cds $s $a;; esac; done < data/ref/assemblies.tsv
cds Polypterus_senegalus GCF_016835505.1_ASM1683550v1; cds Scleropages_formosus GCF_900964775.1_fSclFor1.1; cds Anguilla_anguilla GCF_013347855.1_fAngAng1.pri
a=$(awk '$1=="Danio_rerio"{print $2}' data/ref/assemblies.tsv); curl -s -o data/ref/Danio_rerio.rna.fna.gz "$N/genomes/all/${a:0:3}/${a:4:3}/${a:7:3}/${a:10:3}/$a/${a}_rna.fna.gz"
# per-sample STAR counts and series matrix for GSE289140 (RNA-extraction batch)
mkdir -p data/expr/onc/raw
curl -s -o data/expr/onc/raw/GSE289140_RAW.tar $G/GSE289nnn/GSE289140/suppl/GSE289140_RAW.tar && tar -xf data/expr/onc/raw/GSE289140_RAW.tar -C data/expr/onc/raw
curl -s -o data/expr/onc/series_matrix.txt.gz $G/GSE289nnn/GSE289140/matrix/GSE289140_series_matrix.txt.gz
echo "revision downloads done"
