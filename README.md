# Zebrafish flotillin paralogs: evolution and expression (Manuscript 2)

Code for all analyses, figures and supplementary tables in:
*Expression divergence of duplicated flotillin genes in zebrafish: subfunctionalisation of flot1 and loss of a conserved alternative exon in flot2b* (Abu Siniyeh et al., in preparation).

Only public data are used (NCBI RefSeq genomes; GEO GSE134055, GSE223922, GSE289140, GSE171426; NCBI RefSeq annotation-release expression counts).

## Correction in v1.1.0
Version 1.0.0 kept the longest isoform of each gene. Many *FLOT2* genes encode two isoforms of equal length that differ in one coding exon, and v1.0.0 compared one version in *flot2a* and gar *FLOT2* with the other version in *flot2b*. This added about ten false differences in zebrafish and overstated the evolutionary rate of *flot2b*. **Do not use the phylogenetic, relative-rate, codon-model or domain results of v1.0.0.** The affected scripts are kept for the record in `scripts/superseded/` and are replaced by scripts 30-35. The Daniocell and optic nerve crush expression analyses are unchanged.

## Scripts (run in order, from the repository root)
| Script | What it does |
|---|---|
| `00_download.sh` | Downloads all public inputs into `./data` |
| `00b_prepare.py` | Small inputs for the later scripts: run `prepare` before 01 (human queries, BLASTP hits) and `tables` after 01 (exon lengths, named protein set, functional sites) |
| `01_extract_flot.py` | Finds flotillin genes in the 15 original RefSeq proteomes/annotations (name match + BLASTP vs human FLOT1/2), longest isoform, flanking genes |
| `02_czillii_models.py` | (Exploratory, not in the manuscript) flotillin gene models in the *Coptodon zillii* genome |
| `10_onc_rgc.R` | DESeq2 of FACS-purified RGCs after optic nerve crush (GSE289140); *tuba1a* positive control |
| `11_daniocell.py` | Flotillin expression in the Daniocell atlas (GSE223922), by tissue and stage |
| `13_onc_checks.R` | Checks on the submitters' batch-corrected counts (baseMean, genome-wide rank, scope of BH) |
| `14_onc_raw_batch.R` | Main RGC analysis: per-sample STAR counts, DESeq2 `~ batch + time`, paralog interaction tests (Table 2, Figure 4) |
| `15_outgroups.py` | Flotillins in bichir, reedfish, sterlet, arowana and eel; combined 61-protein set |
| `19_paralog_seq.py` | Sequence distinctness of paralog CDS and 3' UTRs (identity, shared 50-mers) |
| `19b_daniocell_bootstrap.py` | Library-level bootstrap intervals for the paralog-share metric |
| `21_synteny_null.py` | Conserved synteny against 2,000 random zebrafish genes |
| `20_figures.py` | Figures 2-4, coding-exon structure and adult tissue-specificity (tau) |
| `30_fetch_matched_isoforms.py` | One protein and CDS per gene (21 species) with *FLOT2* isoforms matched; search for the alternative exon in 27 vertebrate *FLOT2* genes |
| `31_phylogeny_matched.py` | 63-protein tree, vertebrate-only tree of each family (best of three searches), AU topology tests, relative-rate tests with six outgroups |
| `32_codon_models_matched.py` | codon branch models and RELAX, with and without medaka |
| `33_gar_expression.py` | flotillin expression in 94 zebrafish and 36 gar libraries (NCBI annotation-release TPM); comparison of the zebrafish copies and their sum with gar |
| `34_paralog_timing.py` | *flot2a* against *flot2b* at each time point after optic nerve crush (unpaired and paired tests) |
| `35_figures_matched.py` | Figures 1 and 5 |

Scripts 30, 33 and 35 need only an internet connection and Python; 31 also needs MAFFT and IQ-TREE 3, and 32 needs MAFFT, PAML and HyPhy (each takes up to an hour on two cores); 34 needs the GSE289140 files from `00_download.sh`. Run 35 after 30, 31 and 33.

Zebrafish gene IDs (Ensembl 99 / NCBI Gene): flot1a ENSDARG00000001710 / 561345; flot1b ENSDARG00000037998 / 245697; flot2a ENSDARG00000004830 / 245698; flot2b ENSDARG00000069774 / 393612.

## Software
R 4.6.2 (DESeq2 1.52.0, data.table); Python 3 (pandas 3.0.5, SciPy 1.18.1, Biopython 1.88, matplotlib); BLAST+ 2.12.0; MAFFT 7.526; IQ-TREE 3.1.4; PAML 4.10.10; HyPhy 2.5.104; limma; samtools; seqkit.

## Licence
MIT
