# Zebrafish flotillin paralogs: evolution and expression

Analysis code for:
*Divergence of duplicated flotillin genes in zebrafish: loss of a conserved alternative exon in flot2b and complementary expression of the flot1 pair* (Abu Siniyeh and Gagaa, in preparation).

Only public data are used (NCBI RefSeq genomes; GEO GSE134055, GSE223922, GSE289140, GSE171426; NCBI RefSeq annotation-release expression counts).

## Correction in v1.1.0
Version 1.0.0 kept the longest isoform of each gene. Many *FLOT2* genes encode two isoforms of equal length that differ in one coding exon, and v1.0.0 compared one version in *flot2a* and gar *FLOT2* with the other version in *flot2b*. This added about ten false differences in zebrafish and overstated the evolutionary rate of *flot2b*. **Do not use the phylogenetic, relative-rate, codon-model or domain results of v1.0.0.** The affected scripts are kept for the record in `scripts/superseded/` and are replaced by scripts 30-35. The Daniocell and optic nerve crush expression analyses are unchanged.

## Which script makes which result
| Result | Script |
|---|---|
| Figure 1 | `30`, `31` and `47` (data; the FLOT1 tree is from `47`), `35` (drawing) |
| Figures 2, 3, 4 | `20`; `11` and `19b` (data, Figure 3), `14` (data, Figure 4) |
| Figure 5 | `33` (data), `35` (drawing) |
| Figure S1 | `20` |
| Figure S2 | `40` |
| Tables S1a-b, S3 | `01` |
| Tables S1c, S2 | `00b` |
| Table S4a | `20` |
| Tables S4b-c | `11` |
| Table S4d | `10`, `13` |
| Table S4e | submitters' statistics from GSE171426 (files fetched by `00_download.sh`) |
| Table S5a | `15` |
| Table S5b | `21` |
| Table S5c | `19` |
| Table S5d | `19b` |
| Table S5e | `14` |
| Tables S6a-b | `30` |
| Tables S6c, S6e | `31` |
| Table S6d | `32` |
| Tables S6f-g | `33` |
| Table S6h | `34` |
| Table S7b | `47` |
| Table S7c | `37` |
| Tables S8i-j | `39` |
| Tables S8c-d | `44` (data), `45` |
| Tables S8e, S8h | `44` (data), `46` |
| Table S8f, except the eel rows | `41` |
| Table S8k | `36` |
| Table S8l | `38` |
| Table S8m | `42` |
| Table S8n | `47` |
| Table S8o | `43` |

**Not in this repository:** the scripts for Table S7a (exon versions in long reads aligned with minimap2), Tables S8a-b (exon versions counted in short reads with 25-nt sequences specific to one version), Table S8g (maternal transcripts in bulk RNA-seq) and the eel rows of Table S8f (PhyloFish reads aligned to the four coding sequences with minimap2). The methods are described in the article. Tables S8a, S8d and S8f are included as text files in `tables/`, because Figure S2 is drawn from them.

Assembly versions used in the article are listed in its Table S1a. `00_download.sh` fetches the latest RefSeq assembly of the 15 original species, so a later run may use newer versions.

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
| `36_relative_rate_power.py` | Power of the relative-rate tests, gar as outgroup (run after 31) |
| `37_structure_contacts.py` | Contacts of flotillin-2 residues 45-68 in PDB 9BQ2 and 9L3G |
| `38_histone_peaks.py` | H3K4me3 and H3K27ac peaks at the four genes in ten adult tissues (GSE134055, GRCz10) |
| `39_expression_intervals.py` | Bootstrap intervals for the zebrafish-gar comparison and for tau (run after 33) |
| `40_figure_S2.py` | Figure S2 (run after 33 and 38; also reads `tables/` and the Daniocell metadata from `00_download.sh`) |
| `41_other_teleosts.py` | The four genes in tissue libraries of medaka, stickleback, fugu and *Astatotilapia calliptera* (NCBI annotation-release TPM) |
| `42_peptides.py` | Peptides of the four proteins in PeptideAtlas, through the EMBL-EBI Proteins API |
| `43_residue_exposure.py` | Secondary structure, exposure and depth of flotillin-2 residues 45-68 (run after 37) |
| `44_daniocell_stream.py` | Counts of the four flotillins and 14 marker genes in every Daniocell cell, read from the 2.5 GB matrix as it downloads (about 10 minutes) |
| `45_single_cell_pairs_clusters.py` | Detection of two paralogs in the same cells; neural, eye and glial clusters classed from marker genes (run after 44) |
| `46_cell_state_and_maternal.py` | The four genes in neurons and progenitors, and by stage from 3 hpf (run after 45) |
| `47_tree_checks.py` | FLOT1 tree of Figure 1a, branch lengths, topology tests and nucleotide *flot2* trees; repeats both family trees on columns without gaps (run after 31 and before 35) |

Scripts 30, 33 and 35 need only an internet connection and Python; 31 also needs MAFFT and IQ-TREE 3, and 32 needs MAFFT, PAML and HyPhy (each takes up to an hour on two cores); 34 needs the GSE289140 files from `00_download.sh`. Run 35 after 30, 31, 33 and 47. The two trees drawn in Figure 1 are in `trees/`. Scripts 36-46 need only Python; 37, 38, 41 and 42 download their inputs (about 85 MB in all), and 44 reads 2.7 GB without storing it. 47 also needs MAFFT and IQ-TREE 3.

Zebrafish gene IDs (Ensembl 99 / NCBI Gene): flot1a ENSDARG00000001710 / 561345; flot1b ENSDARG00000037998 / 245697; flot2a ENSDARG00000004830 / 245698; flot2b ENSDARG00000069774 / 393612.

## Software
R 4.6.2 (DESeq2 1.52.0, data.table); Python 3 (pandas 3.0.5, SciPy 1.18.1, Biopython 1.88, matplotlib 3.11.2); BLAST+ 2.12.0; MAFFT 7.526; IQ-TREE 3.1.4; PAML 4.10.10; HyPhy 2.5.104; limma; samtools; seqkit.

## Licence
MIT
