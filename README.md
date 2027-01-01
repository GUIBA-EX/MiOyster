**English** · [简体中文](README.zh-CN.md)

# MiOyster, a set of mitochondrial PCR primers for metabarcoding environmental DNA from cupped oysters

**Fei Xia**

Department of Integrated Bioscience, Graduate School of Frontier Sciences, The University of Tokyo, Kashiwa 277-8561, Chiba, Japan

*Correspondence* [xf@g.ecc.u-tokyo.ac.jp](mailto:xf@g.ecc.u-tokyo.ac.jp)

**Preprint** · [PDF](publications/submission/MiOyster_v2.pdf) · [Word](publications/submission/MiOyster_v2.docx) · [Source](publications/submission/MiOyster_v2.md) · [Supporting Information](publications/submission/Supplementary.pdf) · [Data S1](Data_S1/) · [Cite](publications/submission/MiOyster_v2.bib)

**Primers** · [Pairs and lengths](Data_S1/sequences/MiOyster_pairs_with_spans.csv) · [FASTA](Data_S1/sequences/all_testing_primers.fasta) · [CSV](Data_S1/sequences/all_testing_primers.csv) · [16S-S](Data_S1/sequences/16S-S.fasta) · [16S-SD](Data_S1/sequences/16S-SD.fasta) · [COI-SD](Data_S1/sequences/COI-SD.fasta) · [COI-LD](Data_S1/sequences/COI-LD.fasta)

> **Version 2.2** · [Compare 12 primer pairs](#34-comparison-with-published-and-publicly-reported-primers) · [Benchmark data](Data_S1/S24_benchmark.tsv) · [Files and methods](publications/submission/README.md)
>
> Predictions only. The four MiOyster pairs are unchanged from v2.1. Some v1 IDs refer to different sequences.

**Contents** · [Abstract](#abstract) · [Introduction](#1-introduction) · [Methods](#2-materials-and-methods) · [Results](#3-results) · [Non-target matches](#32-predicted-non-target-amplification-and-sensitivity-to-scoring) · [Discussion](#4-discussion) · [Conclusions](#5-conclusions) · [References](#references) · [Binding sites](#primer-binding-sites) · [Project resources](#project-resources)

## Abstract

Environmental DNA surveys of cupped oysters must distinguish closely related species while limiting amplification of other bivalves. We compared four MiOyster primer pairs with eight published or publicly reported pairs targeting mitochondrial 16S or cytochrome c oxidase subunit I (COI). With up to two mismatches per primer and exact matching at the last three bases, all four MiOyster pairs matched all 43 complete target mitogenomes. Both MiOyster 16S pairs matched all 248 MIDORI2 records spanning four oyster primer windows. A seafood identification pair matched 247 of these records and 1,228 non-target records across the library, compared with three non-targets for each MiOyster pair. The degenerate 16S pair matched 246 of the 248 targets exactly and the non-degenerate pair matched 173. Both MiOyster COI pairs matched all 57 records spanning the four oyster COI windows. Across 1,538 records matched by both, the long insert yielded 358 distinct sequences and the short insert 171. Both regions contained barcodes shared by *Magallana gigas* and *M. angulata*. The comparisons identify candidates for field testing and show where species assignments remain ambiguous.

**Keywords** Environmental DNA · Ostreidae · *Crassostrea* · *Magallana* · primer specificity · barcode sharing

## 1 Introduction

Oyster reefs can harbour several species that are difficult to distinguish by shell form. In Taiwan, DNA barcoding changed the identification of the common cupped oyster from *Crassostrea gigas* to *C. angulata* (Hsiao et al. 2016). Surveys in Guangdong have used both 16S and COI to examine species distributions on oyster reefs (Zhou et al. 2025). The same two regions offer a starting point for surveys that recover DNA directly from the environment.

Existing assays serve different purposes. Gense et al. (2021) targeted oysters in seafood, McDougall and Walker (2021) surveyed oyster diversity in estuarine water and Shi et al. (2024) designed primers for marine molluscs. For surveys of cupped oysters, matches to other oyster genera on the same reef can compete with the focal signal.

The location of sequence variation matters. Differences near a primer’s 3′ end may affect which templates are recovered. Differences between the two binding sites can help distinguish species. Short mitochondrial barcodes are attractive for fragmented DNA (Meusnier et al. 2008), but shortening the region may remove informative sites. Comparing regions on the same reference sequences helps separate the effect of barcode choice from that of sampling.

We developed MiOyster for *Crassostrea* sensu lato (Tables 1 and 2). We compared the four pairs on complete mitogenomes, tested how matching rules affected coverage and examined barcode sharing. We then compared MiOyster with published assays on the same reference records to separate differences in primer matching from differences in database coverage.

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

For the frequency plots we used evaluable 16S records and records spanning both COI regions. We displayed up to two per label, favouring the fewest missing positions. For external comparisons we searched all target records and counted non-targets across each library. For oyster-directed pairs we also compared only records spanning all four windows per marker (Supporting Information S1, sections S6–S7).

![MiOyster 16S windows](publications/submission/figures/Fig1.png)

**Fig. 1.** Positions of the original pair (SD v1), 16S-S (S) and 16S-SD (SD) on NC_001276.1. Arrows mark forward (F) and reverse (R) sites. The 35 records shown represent 18 target labels. Colours give the frequency of each displayed nucleotide among 274 evaluable 16S records. White cells indicate a gap or an unresolved base.

![MiOyster COI windows](publications/submission/figures/Fig2.png)

**Fig. 2.** Positions of COI-SD and COI-LD on the coding sequence of KJ855241.1. Arrows mark forward (F) and reverse (R) sites. The 34 records shown represent 17 target labels. Colours give the frequency of each displayed nucleotide among 1,558 records spanning both COI windows. White cells indicate a gap or an unresolved base.

### 2.4 Barcode sharing and sequence identity

We grouped identical inserts by label after removing primers (Ficetola et al. 2010). We compared 16S inserts record by record and COI inserts on records matched by both pairs. For each label we aligned the most frequent 16S inserts with MAFFT v7.526 (Katoh and Standley 2013) and compared COI inserts directly. Identity excluded gaps in either sequence.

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

### 3.4 Comparison with published and publicly reported primers

We screened eight external pairs alongside MiOyster (Tables S7–S8). We compared all twelve on the same 43 mitogenomes. For the four oyster-directed pairs per marker, we also restricted the comparison to MIDORI2 records spanning all four windows. This restriction required a mapped window irrespective of a primer match. We counted non-target matches in the full library for each marker (Fig. 5).

In the full 16S library, the oyster pair of Gense et al. (2021), here called Gense-Oys, matched 276 target records and each MiOyster pair matched 273, with 267 in common. All nine records unique to Gense-Oys lacked a mapped MiOyster window. Of 248 records spanning all four windows, both MiOyster pairs matched 248, Gense-Oys matched 247 and Ostreid_16S matched 242. Gense-Oys matched 1,228 non-target records, including 1,155 other oysters. All 1,067 non-target matches for Ostreid_16S were oysters.

Both MiOyster COI pairs matched all 57 records spanning the four COI windows, compared with 19 for COI_oys and one for COI_sacc (McDougall and Walker 2021). Of 109 COI_oys target matches in the full library, 89 *M. gigas* records lacked both MiOyster windows. COI_oys matched 35,901 non-targets and COI_sacc matched 6,024, compared with five for COI-SD and four for COI-LD.

The four mollusc pairs from Shi et al. (2024) matched no focal records under the primary rule (Fig. S2). Allowing G–T pairing yielded 241 target matches for MollCOI154 and raised its non-target count from 2,900 to 258,662. We considered the species-specific assays of Wang and Guo (2008) separately because four reverse primers contain deliberate mismatches near the 3′ end (Table S9).

![Comparison with external primer pairs](publications/submission/figures/Fig5.png)

**Fig. 5.** Matches on (A) 43 complete target mitogenomes and (B) shared MIDORI2 windows, with 248 records for 16S and 57 for COI. Dashes mark pairs outside the shared-window analysis. (C) Non-target matches in the full marker libraries on a log10(count + 1) scale. Numbers beside each panel give counts under the two-mismatch rule. Bold labels identify MiOyster. The upper five rows show 16S and the lower seven show COI.

**WC2 comparison.** Full-library counts include partial records among the 309 target 16S and 2,388 target COI entries. Only the shared-window and mitogenome columns compare the same sequences. A dash means that a pair was outside the shared-window comparison. Matches to other oysters or molluscs may be intended by the original assay. Noosa is a project report.

| Pair | Source | Complete genomes | Shared windows | Target records | Target labels | Non-target records |
|---|---|---:|---:|---:|---:|---:|
| **16S-S** | MiOyster | 43/43 | 248/248 | 273 | 18 | 3 |
| **16S-SD** | MiOyster | 43/43 | 248/248 | 273 | 18 | 3 |
| Gense-Oys | [Gense 2021](https://doi.org/10.3390/foods10112618) | 43/43 | 247/248 | 276 | 17 | 1,228 |
| Ostreid_16S | [Noosa 2021](https://noosabiosphere.org.au/wp-content/uploads/2021/12/FINAL-REPORT-Griffith-Oyster-NBRF-Project-Final-Report.pdf#page=20) | 42/43 | 242/248 | 242 | 16 | 1,067 |
| Moll16S | [Shi 2024](https://doi.org/10.1186/s12862-024-02265-8) | 0/43 | — | 0 | 0 | 576 |
| **COI-SD** | MiOyster | 43/43 | 57/57 | 2,210 | 17 | 5 |
| **COI-LD** | MiOyster | 43/43 | 57/57 | 1,552 | 17 | 4 |
| COI_oys | [Noosa 2021](https://noosabiosphere.org.au/wp-content/uploads/2021/12/FINAL-REPORT-Griffith-Oyster-NBRF-Project-Final-Report.pdf#page=20) | 13/43 | 19/57 | 109 | 5 | 35,901 |
| COI_sacc | [Noosa 2021](https://noosabiosphere.org.au/wp-content/uploads/2021/12/FINAL-REPORT-Griffith-Oyster-NBRF-Project-Final-Report.pdf#page=20) | 0/43 | 1/57 | 1 | 1 | 6,024 |
| MollCOI154 | [Shi 2024](https://doi.org/10.1186/s12862-024-02265-8) | 0/43 | — | 0 | 0 | 2,900 |
| MollCOI253 | [Shi 2024](https://doi.org/10.1186/s12862-024-02265-8) | 0/43 | — | 0 | 0 | 126 |
| MollCOI255 | [Shi 2024](https://doi.org/10.1186/s12862-024-02265-8) | 0/43 | — | 0 | 0 | 97 |

Wang and Guo’s five species-specific COI reactions are shown separately in Table S9. Four have deliberate near-terminal mismatches. LCO1490 was assumed as their common forward primer. The 70–600 bp diagnostic screen excludes nuclear 28S and does not model multiplex discrimination.

[Sequences and sources](Data_S1/S23_benchmark_primers.tsv) · [All five rules](Data_S1/S24_benchmark.tsv) · [Target records](Data_S1/S25_targets.tsv) · [Shared windows](Data_S1/S30_oyster_windows.tsv)

<details>
<summary>Fig. S2 · Matches by target label</summary>

![Fig. S2](publications/submission/figures/FigS2.png)

Numbers are matched records. Colour shows the fraction matched among all records under each label.

</details>

## 4 Discussion

### 4.1 Primer coverage depends on the matching rule

The two 16S pairs recovered the same barcode from the same records with one mismatch allowed per primer. Requiring exact matches favoured 16S-SD by 77 records. The primers differ in length as well as degeneracy, so the comparison cannot isolate the effect of degeneracy. Most additional COI matches came from *C. virginica*, which neither COI pair matched under the one-mismatch rule.

The terminal bases influenced apparent selectivity. Removing the terminal constraint raised non-target counts from three to 396 for 16S-S and 1,156 for 16S-SD. G–T pairing reversed the ranking of the two COI combinations. These calculations cannot establish which rule best predicts amplification. Primer bias can also affect relationships between read counts and biomass (Elbrecht and Leese 2015).

### 4.2 Barcode length and reference sampling

The long COI region added only 14 matches to the short region but more than doubled the number of distinct sequences on the common panel. Its 247-bp insert shares just 55 reference positions with the 106-bp short insert (Table 2). The comparison therefore reflects both the length and the location of the barcode.

No insert sequence carried more than one label among the 43 mitogenomes. Once additional accessions were included, even the long COI region contained inserts labelled as both *M. gigas* and *M. angulata*. Genome-wide differentiation between these oysters has been studied independently (Gagnaire et al. 2018). A mitochondrial read matching both names equally well should retain that ambiguity.

The identical COI windows in four non-target records illustrate a related problem. A change of primer position within the shared interval cannot separate those sequences from the matching target records. Voucher-linked sequences would help distinguish uncertain identifications from limited variation in the marker. A shared insert therefore need not identify its source, even when few non-target records match the primers.

### 4.3 Regional evaluation of MiOyster

A regional comparison of 16S-S and 16S-SD could test whether exact matching predicts detection of the same barcode. For COI, it could test whether the predicted gain for *C. virginica* translates into detection in local samples and whether the decline in matches to *Talonostrea* persists on reefs where both genera occur. The alternative COI combination merits comparison in this setting. Of its five lost target records, two were evaluable *M. gigas* mismatches and three lacked evaluable windows.

Reference availability varied sharply. Only 256 of 411 *M. gigas* records were evaluable for COI-SD, compared with all 716 *M. sikamea* records. The 57 records spanning all four oyster COI windows represent a small subset of the library. GB275 informed primer selection and overlaps the mitogenome panel. Independent tests will require samples of known composition. McDougall and Walker (2021) recovered many non-bivalve reads with their COI assays. Our reference counts describe potential matches and cannot predict read proportions. The absence of focal hits for the Shi pairs under our rule likewise cannot establish failure in a mixed sample.

## 5 Conclusions

MiOyster matched most evaluable cupped oyster records and few non-targets under the primary rule. The Gense pair recovered nearly as many targets on the shared 16S panel and many more oysters outside the focal genera, consistent with its broader scope. The two MiOyster COI regions differed in sequence diversity, yet neither resolved all shared barcodes.

## Data availability

[Data S1](Data_S1/) accompanies this manuscript and contains the primer catalogue, record-level results and insert comparisons. Files S23–S30 document the external comparison. The archived MiOyster reference panel and original scanner are available at [the MiOyster repository](https://github.com/GUIBA-EX/MiOyster/tree/336cafcb35938365902aab130ecfc6c20b3ca30a). The MIDORI2 GB275 data release is available at [Zenodo](https://doi.org/10.5281/zenodo.25783633).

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

Folmer O, Black M, Hoeh W, Lutz R, Vrijenhoek R (1994) DNA primers for amplification of mitochondrial cytochrome c oxidase subunit I from diverse metazoan invertebrates. Molecular Marine Biology and Biotechnology 3:294–299.

Gagnaire PA, Lamy JB, Cornette F, Heurtebise S, Dégremont L, Flahauw E, Boudry P, Bierne N, Lapègue S (2018) Analysis of Genome-Wide Differentiation between Native and Introduced Populations of the Cupped Oysters Crassostrea gigas and Crassostrea angulata. Genome Biology and Evolution 10:2518–2534. <https://doi.org/10.1093/gbe/evy194>

Gense K, Peterseil V, Licina A, Wagner M, Cichna-Markl M, Dobrovolny S, Hochegger R (2021) Development of a DNA metabarcoding method for the identification of bivalve species in seafood products. Foods 10:2618. <https://doi.org/10.3390/foods10112618>

Hsiao ST, Chuang SC, Chen KS, Ho PH, Wu CL, Chen CA (2016) DNA barcoding reveals that the common cupped oyster in Taiwan is the Portuguese oyster Crassostrea angulata (Ostreoida; Ostreidae), not C. gigas. Scientific Reports 6:34057. <https://doi.org/10.1038/srep34057>

Katoh K, Standley DM (2013) MAFFT multiple sequence alignment software version 7: improvements in performance and usability. Molecular Biology and Evolution 30:772–780. <https://doi.org/10.1093/molbev/mst010>

Leray M, Knowlton N, Machida RJ (2022) MIDORI2: A collection of quality controlled, preformatted, and regularly updated reference databases for taxonomic assignment of eukaryotic mitochondrial sequences. Environmental DNA 4:894–907. <https://doi.org/10.1002/edn3.303>

McDougall C, Walker S (2021) Assessing natural resources in the Noosa Biosphere to restore a functional estuary. Final report. Noosa Biosphere Reserve Foundation, Australia. [Report](https://noosabiosphere.org.au/wp-content/uploads/2021/12/FINAL-REPORT-Griffith-Oyster-NBRF-Project-Final-Report.pdf)

Meusnier I, Singer GAC, Landry JF, Hickey DA, Hebert PDN, Hajibabaei M (2008) A universal DNA mini-barcode for biodiversity analysis. BMC Genomics 9:214. <https://doi.org/10.1186/1471-2164-9-214>

Shi X, Jiang Y, Cao L, Zeng C (2024) Development of environmental DNA metabarcoding primers for marine mollusks and comparison with published primers. BMC Ecology and Evolution 24:73. <https://doi.org/10.1186/s12862-024-02265-8>

Untergasser A, Cutcutache I, Koressaar T, Ye J, Faircloth BC, Remm M, Rozen SG (2012) Primer3—new capabilities and interfaces. Nucleic Acids Research 40:e115. <https://doi.org/10.1093/nar/gks596>

Wang H, Guo X (2008) Identification of Crassostrea ariakensis and related oysters by multiplex species-specific PCR. Journal of Shellfish Research 27:481–487. DOI 10.2983/0730-8000(2008)27[481:IOCAAR]2.0.CO;2.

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

**Earlier versions** · [v2.1](https://github.com/GUIBA-EX/MiOyster/tree/v2.1) · [v2](https://github.com/GUIBA-EX/MiOyster/tree/v2) · [v1](https://github.com/GUIBA-EX/MiOyster/tree/v1)

The [full v2.2 archive](https://github.com/GUIBA-EX/MiOyster/tree/v2.2) includes the earlier reports, intermediate files and TIFF exports. The [current catalogue](Data_S1/sequences/) contains the four final pairs.
