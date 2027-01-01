**English** · [简体中文](README.zh-CN.md)

# MiOyster, a set of mitochondrial PCR primers for metabarcoding environmental DNA from cupped oysters

**Fei Xia**

Department of Integrated Bioscience, Graduate School of Frontier Sciences, The University of Tokyo, Kashiwa 277-8561, Chiba, Japan

*Correspondence* [xf@g.ecc.u-tokyo.ac.jp](mailto:xf@g.ecc.u-tokyo.ac.jp)

[PDF](publications/submission/MiOyster_v2.pdf) · [Word](publications/submission/MiOyster_v2.docx) · [Source](publications/submission/MiOyster_v2.md) · [Supporting Information](publications/submission/Supplementary.pdf) · [Data S1](Data_S1/) · [Cite](publications/submission/MiOyster_v2.bib)

**Primers** · [Pairs and lengths](Data_S1/sequences/MiOyster_pairs_with_spans.csv) · [FASTA](Data_S1/sequences/all_testing_primers.fasta) · [CSV](Data_S1/sequences/all_testing_primers.csv) · [16S-S](Data_S1/sequences/16S-S.fasta) · [16S-SD](Data_S1/sequences/16S-SD.fasta) · [COI-SD](Data_S1/sequences/COI-SD.fasta) · [COI-LD](Data_S1/sequences/COI-LD.fasta)

> **Version 2.1** · The non-degenerate **16S-S** (formerly 16S-A5) joins 16S-SD, COI-SD and COI-LD. Results are computational predictions. [Version 2](https://github.com/GUIBA-EX/MiOyster/tree/v2) retains the previous three pairs. [Version 1](https://github.com/GUIBA-EX/MiOyster/tree/v1) used some of the same IDs for different sequences.

**Contents** · [Abstract](#abstract) · [Introduction](#1-introduction) · [Methods](#2-materials-and-methods) · [Results](#3-results) · [Non-target matches](#32-predicted-non-target-amplification-and-sensitivity-to-scoring) · [Discussion](#4-discussion) · [Conclusions](#5-conclusions) · [References](#references) · [Binding sites](#primer-binding-sites) · [Project resources](#project-resources)

## Abstract

Cupped oysters can be difficult to distinguish in environmental DNA (eDNA) surveys because variation at primer sites affects detection and different species can share a barcode. We evaluated four MiOyster primer pairs targeting three mitochondrial regions. Two pairs flank the same 16S barcode. The non-degenerate 16S-S and degenerate 16S-SD matched 37 and 43 of 43 complete target mitogenomes exactly. Short and long cytochrome c oxidase subunit I (COI) pairs matched 21 and 14 exactly. In MIDORI2, 16S-SD matched 270 of 274 evaluable target records exactly, compared with 193 for 16S-S. Allowing one mismatch per primer while keeping the last three bases matched brought both pairs to the same 273 targets and three non-targets. Allowing two mismatches per primer left these counts unchanged. At this threshold, the two COI pairs together matched 2,224 of 2,229 targets and five non-targets. Across 1,538 records matched by both COI pairs, the long insert yielded 358 distinct sequences and the short insert 171. Both contained barcodes shared by *Magallana gigas* and *M. angulata*. The 16S comparison shows how primer choice can affect exact matching without changing the barcode. Shared barcodes limit the certainty of some species assignments.

**Keywords** Environmental DNA · Ostreidae · *Crassostrea* · *Magallana* · primer specificity · barcode sharing

## 1 Introduction

Oyster reefs can harbour several species that are difficult to distinguish by shell form. In Taiwan, DNA barcoding changed the identification of the common cupped oyster from *Crassostrea gigas* to *C. angulata* (Hsiao et al. 2016). Surveys in Guangdong have used both 16S and COI to examine species distributions on oyster reefs (Zhou et al. 2025). The same two regions offer a starting point for surveys that recover DNA directly from the environment.

Broad molluscan primers allow many taxa to be surveyed together (Shi et al. 2024). A survey focused on cupped oysters has a different priority. The primers must accommodate variation among the focal species while limiting matches to other oysters that occur on the same reefs. A narrow range of reference sequences can make a primer pair appear more selective than it is.

The location of sequence variation matters. Differences near a primer’s 3′ end may affect which templates are recovered. Differences between the two binding sites can help distinguish species. Short mitochondrial barcodes are attractive for fragmented DNA (Meusnier et al. 2008), but shortening the region may remove informative sites. Comparing regions on the same reference sequences helps separate the effect of barcode choice from that of sampling.

We developed MiOyster for *Crassostrea* sensu lato (Tables 1 and 2). We first compared four primer pairs on the same complete mitogenomes. We then used larger public reference libraries to ask how matching rules affected target coverage and non-target matches. Finally, we examined how much additional sequence variation the longer COI region captured and whether it resolved cases of barcode sharing.

**Table 1.** MiOyster primer pairs and reference product lengths. The first four rows give the selected pairs. The remaining rows document the screening pairs, alternatives and original v1 designs used for comparison. The reference sequences are NC_001276.1 for 16S and the COI coding sequence of KJ855241.1.

| Gene | Set | Pair | Forward (5′–3′) | Reverse (5′–3′) | bp |
| --- | --- | --- | --- | --- | --- |
| 16S | Main | S | AAAGACCCCGTGCAACTTTG | GGCGTAACTTCTCCTATGATCGA | 148 |
| 16S | Main | SD | GACCCCGTGCAACTTTG | CGTARCTTCTCCTWKGATCGA | 143 |
| COI | Main | SD | AAYGCATTTAGATTTTGRRT | GCAAGGTCYATRCARAC | 143 |
| COI | Main | LD | AGRTCTCTTATTCGYTGRAG | ATTGTYCATCCTGCBCC | 284 |
| COI | Screen | SD | TGCTTCWAGTWGCAGAYAT | CCATGATARGAGTAAGTBGA | 160 |
| COI | Screen | LD | AGRTCTCTTATTCGYTGRAG | GAGGGTARATTGTYCAYCC | 292 |
| COI | Alt | SD | AYGCATTTAGATTYTGRGT | GCAAGGTCYATRCARAC | 142 |
| COI | Alt | LD | ATGCTTSAAGTRGCRGA | CCYCCAACWGATCGYAT | 269 |
| 16S | v1 | SD | ARAAGACCCCGTGCAACTTTG | GCCTGTTATCCCCGGCGTA | 162 |
| COI | v1 | SD | ATGCTTCWAGTWGCAGAYATRC | CYCCATGATARGAGTAAGTBGA | 163 |
| COI | v1 | LD | TYAGGTCTCTTATTCGYTGRAG | GGAGGGTARATTGTYCAYCC | 295 |

S and L indicate short and long products. D indicates degeneracy in at least one primer. Both 16S pairs flank a 105-bp reference insert. The COI inserts span 106 and 247 bp. Screen denotes the intermediate COI pairs. Alt indicates the alternative COI pairs. The v1 short COI pair, included as a historical comparator, exceeds the current limit of eight variants per primer.

**Table 2.** Oligonucleotides in the four MiOyster pairs. The final column gives the reference coordinates in primer orientation and the number of sequence variants represented by the IUPAC codes.

| Pair | Primer | Sequence (5′–3′) | Position and degeneracy |
| --- | --- | --- | --- |
| 16S-S | 16S-S_F | AAAGACCCCGTGCAACTTTG | 17,547–17,566 (1) |
| 16S-S | 16S-S_R | GGCGTAACTTCTCCTATGATCGA | 17,694–17,672 (1) |
| 16S-SD | 16S-SD_F | GACCCCGTGCAACTTTG | 17,550–17,566 (1) |
| 16S-SD | 16S-SD_R | CGTARCTTCTCCTWKGATCGA | 17,692–17,672 (8) |
| COI-SD | COI-SD_F | AAYGCATTTAGATTTTGRRT | 370–389 (8) |
| COI-SD | COI-SD_R | GCAAGGTCYATRCARAC | 512–496 (8) |
| COI-LD | COI-LD_F | AGRTCTCTTATTCGYTGRAG | 178–197 (8) |
| COI-LD | COI-LD_R | ATTGTYCATCCTGCBCC | 461–445 (6) |

The suffixes `_F` and `_R` indicate forward and reverse primers. The project prefix is optional (`COI-SD_F` or `MiOyster-COI-SD_F`). The catalogue in Data S1 links the four selected pairs to their original search codes 16S-A5, 16S-A6, S303 and L207, respectively. The suffixes S, SD and LD also occur in the archived v1 catalogue, where they refer to different sequences.

[Project FASTA](Data_S1/sequences/MiOyster_S-L.fasta) · [Project CSV](Data_S1/sequences/MiOyster_S-L.csv) · [Identifier history](Data_S1/sequences/identifier_history.tsv)

## 2 Materials and methods

### 2.1 Primer sets and reference sequences

MiOyster comprises two 16S pairs (16S-S and 16S-SD) and two COI pairs (COI-SD and COI-LD). The catalogue marks earlier designs with a v1 prefix. We limited each oligonucleotide to eight sequence variants, calculated as the product of the numbers of allowed bases across its positions.

We compared all four pairs on the same 43 complete target mitogenomes representing 11 labels in the original MiOyster panel. We then screened the species-labelled UNIQ release of MIDORI2 GB275 (Leray et al. 2022). The 16S and COI libraries contained 475,603 and 3,240,715 records, respectively. The two sources share accessions.

We retained the names supplied with each panel and included *Magallana* within *Crassostrea* sensu lato. The target list yielded 309 MIDORI2 records with 18 labels for 16S and 2,388 with 17 labels for COI. We counted *Talonostrea*, other oysters outside the focal genera and records from other named families as non-targets. We reported other or unresolved labels in the focal genera and unresolved families separately.

### 2.2 Selection of primer regions

We varied primer positions, lengths and IUPAC codes at polymorphic sites. Within the original 162-bp 16S product, 16S-S spans 148 bp and 16S-SD spans 143 bp. Both flank positions 17,567–17,671 of NC_001276.1 (Fig. 1). The two COI products span 143 and 284 bp (Fig. 2). They overlap by 92 bp on KJ855241.1. The short product extends 51 bp beyond the end of the long product.

We compared 19 candidate 16S pairs and retained a non-degenerate and a degenerate pair for the same insert. The final COI screen included 49 short and 65 long pairs. Two intermediate pairs, SD-screen and LD-screen, provided a baseline that met the eight-variant limit. The original short COI pair exceeded that limit. We estimated melting temperatures with Primer3 (Untergasser et al. 2012). Supporting Information S1 gives the selection criteria and reference coordinates.

We evaluated each pair separately. We counted each record once in the union of the short and long COI matches. Among the 3,185 combinations, we first sought to retain all target records matched by the screening pairs and minimise non-target matches. We then compared individual coverage, exact matches and sensitivity to scoring. We retained SD-alt and LD-alt for comparison.

### 2.3 Target and non-target matches

We searched both strands for unambiguous products of 70–450 bp. The primary rule allowed up to two mismatches per primer and required the last three bases at each 3′ end to match. We also scored exact matches and matches with at most one mismatch per primer. Two separate sensitivity analyses allowed G–T pairing or removed the terminal constraint. Each record counted once per rule, regardless of product count.

We projected reference coordinates by local alignment in Biopython (Cock et al. 2009). A record was evaluable if it spanned the required window or yielded a product under the primary rule. For the COI union, at least one window had to be evaluable. We used record identifiers including sequence coordinates to track gains and losses when binding sites changed.

For the nucleotide frequency plots, we used all evaluable 16S records and COI records spanning both windows. We displayed up to two records per label, prioritising those with the fewest missing positions.

![MiOyster 16S windows](publications/submission/figures/Fig1.png)

**Fig. 1.** Positions of the original pair (SD v1), 16S-S (S) and 16S-SD (SD) on NC_001276.1. Arrows mark forward (F) and reverse (R) sites. The 35 records shown represent 18 target labels. Colours give the frequency of each displayed nucleotide among 274 evaluable 16S records. White cells indicate a gap or an unresolved base.

![MiOyster COI windows](publications/submission/figures/Fig2.png)

**Fig. 2.** Positions of COI-SD and COI-LD on the coding sequence of KJ855241.1. Arrows mark forward (F) and reverse (R) sites. The 34 records shown represent 17 target labels. Colours give the frequency of each displayed nucleotide among 1,558 records spanning both COI windows. White cells indicate a gap or an unresolved base.

### 2.4 Barcode sharing and sequence identity

We removed primer sequences and grouped identical inserts by their original labels (Ficetola et al. 2010). We checked insert identity between 16S pairs record by record. We compared all three regions on the 43 mitogenomes and the two COI regions on MIDORI2 records matched by both pairs. For each label and region, we selected the most frequent insert for the identity matrices. We aligned 16S inserts with MAFFT v7.526 (Katoh and Standley 2013) and compared COI inserts directly. Pairwise identity excluded positions with gaps in either sequence.

## 3 Results

### 3.1 Matching on complete genomes and public reference records

Of 43 complete mitogenomes, 16S-S matched 37 exactly and 16S-SD matched all 43. COI-SD matched 21 exactly and COI-LD matched 14. With up to one mismatch per primer, the counts rose to 43 for both 16S pairs, 40 for COI-SD and 36 for COI-LD. All four pairs matched all 43 under the primary rule (Data S1, S21).

In MIDORI2, 16S-S matched 193 of 274 evaluable targets exactly and 16S-SD matched 270. All 77 additional exact matches required at most one mismatch per primer with 16S-S. Both pairs then recovered the same 273 records, missing one *M. gigas* record (Fig. S1, Data S1, S22). COI-SD and COI-LD matched 1,281 of 2,226 and 323 of 1,561 records exactly. Coverage exceeded 99% for each pair under the primary rule (Fig. 3, Table 3). [S22](Data_S1/S22_16S_comparison.tsv)

Of the 2,224 records matched by either COI pair, 1,538 matched both, 672 matched only COI-SD and 14 matched only COI-LD. Each pair recovered the three records that the other had lost relative to its screening control (Data S1, file S9).

Together the two COI pairs retained all 2,102 screening matches and added 122. Of the gains, 117 were *C. virginica*, four *C. tulipa* and one *C. rhizophorae*. For *C. virginica*, COI-SD matched 192 of 194 records under the primary rule and none with at most one mismatch per primer (Fig. S1).

![Target coverage and non-target matches](publications/submission/figures/Fig3.png)

**Fig. 3.** (A) Percentage of evaluable target records matched by each pair. (B) Non-target records in the corresponding MIDORI2 library. Tick labels show counts on a log10(count + 1) scale. Lines connect the three mismatch limits. SD-alt and LD-alt are alternative COI pairs. Denominators are given in Table 3.

### 3.2 Predicted non-target amplification and sensitivity to scoring

**Table 3.** Targets and non-targets in MIDORI2. Each target cell gives the number of matches over the evaluable records for that pair. The last row counts each record once across the two selected COI pairs.

| Pair | Exact | ≤1 mismatch | ≤2 mismatches | Non-targets (≤2) |
| --- | ---: | ---: | ---: | ---: |
| 16S-S | 193/274 | 273/274 | 273/274 | 3 |
| 16S-SD | 270/274 | 273/274 | 273/274 | 3 |
| COI-SD | 1,281/2,226 | 1,837/2,226 | 2,210/2,226 | 5 |
| COI-LD | 323/1,561 | 1,165/1,561 | 1,552/1,561 | 4 |
| COI-SD-alt | 1,477/2,226 | 1,889/2,226 | 2,209/2,226 | 5 |
| COI-LD-alt | 1,120/2,218 | 1,725/2,218 | 2,191/2,218 | 5 |
| COI-SD or LD | 1,601/2,229 | 1,866/2,229 | 2,224/2,229 | 5 |

**Non-target records by primer pair.** WC2 requires a match at the last three bases and allows up to two mismatches per primer. The first three taxonomic columns sum to the WC2 total. Other labels in the focal genera are reported separately. The two rightmost columns each change one matching rule.

| Pair | *Talonostrea* | Other Ostreidae | Other families | WC2 total | Other focal labels | G–T allowed | No terminal constraint |
|---|---:|---:|---:|---:|---:|---:|---:|
| 16S-S | 0 | 2 | 1 | 3 | 14 | 41 | 396 |
| 16S-SD | 0 | 2 | 1 | 3 | 14 | 49 | 1,156 |
| COI-SD | 1 | 4 | 0 | 5 | 38 | 20 | 6 |
| COI-LD | 1 | 3 | 0 | 4 | 31 | 362 | 17 |

The two COI searches together matched **5**, **378** and **19** unique non-target records under WC2, G–T pairing and removal of the terminal constraint, respectively. These counts describe database matches. Amplification in environmental samples remains untested.

[Pair counts](Data_S1/S1_assays.tsv) · [Non-target records](Data_S1/S4_background.tsv) · [COI unions](Data_S1/S6_combinations.tsv)

Both 16S pairs matched the same three non-target records, down from 70 for the original pair. The two COI pairs together matched five, compared with 51 for the screening pairs. This was the lowest count among combinations retaining all previous target matches. Of the 46 records that matched LD-screen but no longer matched COI-LD, 44 were *Talonostrea*. All 46 spanned the revised window.

Allowing G–T pairing raised non-target counts to 41 for 16S-S and 49 for 16S-SD. The COI screening pairs then matched 350 non-targets, the selected pairs 378 and the alternatives 145. The alternatives lost five earlier target matches. Removing the terminal constraint alone raised the 16S counts to 396 and 1,156, respectively (Table S5).

### 3.3 Barcode sharing among labels

The two 16S pairs yielded identical inserts for every matched target in both datasets. On the 43 mitogenomes, each yielded 14 distinct inserts, compared with 17 for COI-SD and 20 for COI-LD. Each insert carried a single label.

All three regions showed barcode sharing in MIDORI2 (Table 4). On the 1,538 records matched by both COI pairs, the long region yielded 358 distinct sequences and the short region 171. Three short inserts and two long inserts carried both *M. gigas* and *M. angulata* labels. Figure 4 shows within-genus identities for all three regions.

All three 16S non-target records shared an insert with *M. gigas*. Four COI non-target records shared a continuous 414-bp sequence with target records across positions 178–591, encompassing both COI products.

**Table 4.** Barcode sharing in complete mitogenomes and MIDORI2. The first four rows use the same 43 genomes. The last two rows use the same 1,538 COI records. Each distinct insert counts once. The last column counts inserts shared by *M. gigas* and *M. angulata*.

| Panel | Pair | Records | Distinct inserts | Multiple labels | Both names |
| --- | --- | ---: | ---: | ---: | ---: |
| Mitogenomes | 16S-S | 43 | 14 | 0 | 0 |
| Mitogenomes | 16S-SD | 43 | 14 | 0 | 0 |
| Mitogenomes | COI-SD | 43 | 17 | 0 | 0 |
| Mitogenomes | COI-LD | 43 | 20 | 0 | 0 |
| MIDORI2 | 16S-S | 273 | 58 | 5 | 1 |
| MIDORI2 | 16S-SD | 273 | 58 | 5 | 1 |
| MIDORI2 | COI-SD | 1,538 | 171 | 8 | 3 |
| MIDORI2 | COI-LD | 1,538 | 358 | 12 | 2 |

![Within-genus barcode identity](publications/submission/figures/Fig4.png)

**Fig. 4.** Pairwise identity of representative inserts within *Crassostrea* and *Magallana*. The top row represents both 16S pairs. Each panel includes one sequence per database label. The two axes follow the same order. The colour scale spans 50–100% identity in every panel. Data S1, file S20 identifies the records used.

## 4 Discussion

### 4.1 Primer coverage depends on the matching rule

The two 16S pairs recovered the same barcode from the same records with one mismatch allowed per primer. Requiring exact matches favoured 16S-SD by 77 records. The primers differ in length as well as degeneracy, so the comparison cannot isolate the effect of degeneracy. Most additional COI matches came from *C. virginica*, which neither COI pair matched under the one-mismatch rule.

The terminal bases also influenced the apparent selectivity of both 16S pairs. With no terminal constraint, 16S-S matched fewer non-targets than 16S-SD (396 versus 1,156). For COI, allowing G–T pairing changed which pair combination appeared more selective. The calculations cannot establish which rule best predicts enrichment in environmental samples. Primer bias can also affect the relationship between sequence counts and biomass (Elbrecht and Leese 2015).

### 4.2 Barcode length and reference sampling

The long COI region added only 14 matches to the short region but more than doubled the number of distinct sequences on the common panel. Its 247-bp insert shares just 55 reference positions with the 106-bp short insert (Table 2). The comparison therefore reflects both the length and the location of the barcode.

No insert sequence carried more than one label among the 43 mitogenomes. Once additional accessions were included, even the long COI region contained inserts labelled as both *M. gigas* and *M. angulata*. Genome-wide differentiation between these oysters has been studied independently (Gagnaire et al. 2018). A mitochondrial read matching both names equally well should retain that ambiguity.

The identical COI windows in four non-target records illustrate a related problem. A change of primer position within the shared interval cannot separate those sequences from the matching target records. Voucher-linked sequences would help distinguish uncertain identifications from limited variation in the marker.

### 4.3 Regional evaluation of MiOyster

A regional comparison of 16S-S and 16S-SD could test whether exact matching predicts detection of the same barcode. For COI, it could test whether the predicted gain for *C. virginica* translates into detection in local samples and whether the decline in matches to *Talonostrea* persists on reefs where both genera occur. The alternative COI combination merits comparison in this setting. Of its five lost target records, two were evaluable *M. gigas* mismatches and three lacked evaluable windows.

Sampling also varied among labels. Only 256 of 411 *M. gigas* records were evaluable for COI-SD, compared with all 716 *M. sikamea* records. The database informed primer selection, and the mitogenome panel overlaps that database. Independent evaluation will require samples of known composition.

## 5 Conclusions

MiOyster includes four primer pairs for three mitochondrial regions. The non-degenerate 16S-S and degenerate 16S-SD recovered identical inserts under the primary rule. More targets matched 16S-SD exactly. COI-SD accounted for most COI matches, while COI-LD distinguished more sequence variants. Shared inserts in all three regions limit the certainty of some species assignments.

## Data availability

[Data S1](Data_S1/) accompanies this manuscript and contains the primer catalogue, record-level results and insert comparisons. The archived MiOyster reference panel and original scanner are available at [the MiOyster repository](https://github.com/GUIBA-EX/MiOyster/tree/336cafcb35938365902aab130ecfc6c20b3ca30a). The MIDORI2 GB275 data release is available at [Zenodo](https://doi.org/10.5281/zenodo.25783633).

## Declarations

**Author contributions.** Fei Xia conceived the study, directed the analyses and prepared the manuscript.

**Funding.** This research received no specific funding.

**Competing interests.** The author declares no competing interests.

**Ethics.** The analysis used public sequence records and involved no new sampling.

**AI assistance.** OpenAI Codex assisted with the analysis scripts, data checks, figures and manuscript drafting. The author is responsible for the interpretation and final text.

## References

Cock PJA, Antao T, Chang JT, Chapman BA, Cox CJ, Dalke A, Friedberg I, Hamelryck T, Kauff F, Wilczynski B, de Hoon MJL (2009) Biopython: freely available Python tools for computational molecular biology and bioinformatics. Bioinformatics 25:1422–1423. <https://doi.org/10.1093/bioinformatics/btp163>

Elbrecht V, Leese F (2015) Can DNA-based ecosystem assessments quantify species abundance? Testing primer bias and biomass–sequence relationships with an innovative metabarcoding protocol. PLOS ONE 10:e0130324. <https://doi.org/10.1371/journal.pone.0130324>

Ficetola GF, Coissac E, Zundel S, Riaz T, Shehzad W, Bessière J, Taberlet P, Pompanon F (2010) An In silico approach for the evaluation of DNA barcodes. BMC Genomics 11:434. <https://doi.org/10.1186/1471-2164-11-434>

Gagnaire PA, Lamy JB, Cornette F, Heurtebise S, Dégremont L, Flahauw E, Boudry P, Bierne N, Lapègue S (2018) Analysis of Genome-Wide Differentiation between Native and Introduced Populations of the Cupped Oysters Crassostrea gigas and Crassostrea angulata. Genome Biology and Evolution 10:2518–2534. <https://doi.org/10.1093/gbe/evy194>

Hsiao ST, Chuang SC, Chen KS, Ho PH, Wu CL, Chen CA (2016) DNA barcoding reveals that the common cupped oyster in Taiwan is the Portuguese oyster Crassostrea angulata (Ostreoida; Ostreidae), not C. gigas. Scientific Reports 6:34057. <https://doi.org/10.1038/srep34057>

Katoh K, Standley DM (2013) MAFFT multiple sequence alignment software version 7: improvements in performance and usability. Molecular Biology and Evolution 30:772–780. <https://doi.org/10.1093/molbev/mst010>

Leray M, Knowlton N, Machida RJ (2022) MIDORI2: A collection of quality controlled, preformatted, and regularly updated reference databases for taxonomic assignment of eukaryotic mitochondrial sequences. Environmental DNA 4:894–907. <https://doi.org/10.1002/edn3.303>

Meusnier I, Singer GAC, Landry JF, Hickey DA, Hebert PDN, Hajibabaei M (2008) A universal DNA mini-barcode for biodiversity analysis. BMC Genomics 9:214. <https://doi.org/10.1186/1471-2164-9-214>

Shi X, Jiang Y, Cao L, Zeng C (2024) Development of environmental DNA metabarcoding primers for marine mollusks and comparison with published primers. BMC Ecology and Evolution 24:73. <https://doi.org/10.1186/s12862-024-02265-8>

Untergasser A, Cutcutache I, Koressaar T, Ye J, Faircloth BC, Remm M, Rozen SG (2012) Primer3—new capabilities and interfaces. Nucleic Acids Research 40:e115. <https://doi.org/10.1093/nar/gks596>

Zhou Z, Qiu H, Chen Y, Qiu J, Zhang Y, Zhang J (2025) Species identity and spatial patterns of common oysters at oyster reefs of Guangdong, China. Frontiers in Marine Science 12:1602823. <https://doi.org/10.3389/fmars.2025.1602823>

## Primer binding sites

Each target row shows a representative binding pattern for one label. The lower rows show non-target matches. Dots mark compatible bases, orange letters mark mismatches and teal shading marks the last three bases at the 3′ end. Both sites are shown in primer orientation. [S13](Data_S1/S13_binding_sites.tsv)

### 16S-S

[![16S-S_F / 16S-S_R](publications/submission/figures/16S-S.png)](publications/submission/figures/16S-S.pdf)

### 16S-SD

[![16S-SD_F / 16S-SD_R](publications/submission/figures/16S-SD.png)](publications/submission/figures/16S-SD.pdf)

### COI-SD

[![COI-SD_F / COI-SD_R](publications/submission/figures/COI-SD.png)](publications/submission/figures/COI-SD.pdf)

### COI-LD

[![COI-LD_F / COI-LD_R](publications/submission/figures/COI-LD.png)](publications/submission/figures/COI-LD.pdf)

## Project resources

[Manuscript files and methods](publications/submission/README.md) · [Supplementary Word](publications/submission/Supplementary.docx) · [Supplementary source](publications/submission/Supplementary.md) · [Figures](publications/submission/figures/) · [Scripts](publications/submission/source/)

[Coordinates and lengths](Data_S1/sequences/primer_pairs.csv) · [Oligonucleotides](Data_S1/sequences/oligos.csv) · [Search codes and comparators](Data_S1/sequences/name_crosswalk.tsv)

The original files in `sequences/`, `markers/` and the offline HTML reports belong to [v1](https://github.com/GUIBA-EX/MiOyster/tree/v1). Use [Data S1](Data_S1/) for the current sequences and results.
