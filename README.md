# Zebrafish flotillin paralogs: evolution and expression (Manuscript 2)

Code for all analyses, figures and supplementary tables in:
*Division of labour between duplicated flotillin genes in zebrafish* (Abu Siniyeh et al., in preparation).

Only public data are used (NCBI RefSeq genomes; GEO GSE134055, GSE223922, GSE289140, GSE171426).

## Scripts (run in order, from the repository root)
| Script | What it does |
|---|---|
| `00_download.sh` | Downloads all public inputs into `./data` |
| `01_extract_flot.py` | Finds flotillin genes in the 15 original RefSeq proteomes/annotations (name match + BLASTP vs human FLOT1/2), longest isoform, flanking genes |
| `02_czillii_models.py` | (Exploratory, not in the manuscript) flotillin gene models in the *Coptodon zillii* genome |
| `10_onc_rgc.R` | DESeq2 of FACS-purified RGCs after optic nerve crush (GSE289140); *tuba1a* positive control |
| `11_daniocell.py` | Flotillin expression in the Daniocell atlas (GSE223922), by tissue and stage |
| `12_relative_rate.py` | Tajima relative-rate tests of paralog pairs vs spotted gar |
| `13_onc_checks.R` | Checks on the submitters' batch-corrected counts (baseMean, genome-wide rank, scope of BH) |
| `14_onc_raw_batch.R` | Main RGC analysis: per-sample STAR counts, DESeq2 `~ batch + time`, paralog interaction tests (Table 2, Figure 4) |
| `15_outgroups.py` | Flotillins in bichir, reedfish, sterlet, arowana and eel; combined 61-protein set |
| `15b_phylo_ext.sh` | Extended alignment, ML tree, constrained trees and AU topology test |
| `16_dnds.py` | Codon branch models (PAML codeml) for the flot1 and flot2 pairs |
| `17_domains.py` | Lineage-specific amino-acid changes by protein domain |
| `18_relrate_ext.py` | Tajima relative-rate tests in nine teleosts with BH correction and sign test |
| `19_paralog_seq.py` | Sequence distinctness of paralog CDS and 3' UTRs (identity, shared 50-mers) |
| `19b_daniocell_bootstrap.py` | Library-level bootstrap intervals for the paralog-share metric |
| `21_synteny_null.py` | Conserved synteny against 2,000 random zebrafish genes |
| `20_figures.py` | Figures 1–4 and adult tissue-specificity (tau) |

The original 15-species alignment and tree (MAFFT L-INS-i 7.505, ClipKIT 2.14.0, IQ-TREE 2.0.7 with ModelFinder, 1,000 SH-aLRT and UFBoot) were run from the shell with the commands given in the Methods; the extended 20-species analysis is scripted in `15b_phylo_ext.sh`. Run `20_figures.py` last.

Zebrafish gene IDs (Ensembl 99 / NCBI Gene): flot1a ENSDARG00000001710 / 561345; flot1b ENSDARG00000037998 / 245697; flot2a ENSDARG00000004830 / 245698; flot2b ENSDARG00000069774 / 393612.

## Software
R 4.6.2 (DESeq2 1.52.0, data.table); Python 3 (pandas 3.0.5, SciPy 1.18.1, Biopython 1.88, matplotlib); BLAST+ 2.12.0; MAFFT 7.505; ClipKIT 2.14.0; IQ-TREE 2.0.7; PAML 4.9j; limma; samtools; seqkit.

## Licence
MIT
