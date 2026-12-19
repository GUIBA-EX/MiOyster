# Supplementary information

**MiOyster: in silico evaluation of 16S and COI primers for cupped oyster eDNA metabarcoding**

Fei Xia · The University of Tokyo · xf@g.ecc.u-tokyo.ac.jp

## Supplementary methods

### Reference selection and exclusions

We searched NCBI Nucleotide by marker, taxon, title and length, supplemented by individual accessions and archived marine reference panels. Query terms, retrieval dates and versioned identifiers reside in the raw data directories. We retained 114 accepted complete Ostreidae records and collapsed them to 90 label–sequence combinations. The two analyses share the same 90 records. A sequence digest was calculated before any rotation of circular references. Different start coordinates or fragment lengths can therefore leave multiple records representing the same biological material.

The 16S fragment set contained 3,326 records with a mitochondrial source and supporting ribosomal annotation, yielding 1,396 representatives. The COI fragment set comprised 7,045 records and 4,271 representatives. For COI we checked the coding feature, organelle, verification status and internal stops under translation table 5. Records set aside for audit did not contribute to the curated insert libraries. We retained conflicting labels on otherwise accepted records, including identical sequences assigned to distinct genera.

### Alignment and evaluation

For 16S we projected homologous intervals onto NC_001276.1 positions 17,340–17,790 in both orientations using local alignment. Scores for a match, substitution, gap opening and extension were +2, −3, −6 and −1. We required mapped endpoints, an unambiguous interval of 70–450 bp and at least 65% identity using the longer span as denominator. Binding-site indels were flagged separately. A second check excluded products with a site closer than five nucleotides to a fragment end.

For COI, MAFFT aligned coding sequences from complete references. The non-gap columns of KJ855241.1 defined the coordinate system. Other records were projected by local alignment using scores of +2, −2, −9 and −2. We required at least 66% identity over covered columns and an unambiguous projected span. A paired WC2 hit in the original record also counted as evaluable. For a mixture negative we required the outer span 331–499. Four regional positives covered a subset of component windows. Restricting the mixture to the full outer span gave 1,773 exact matches in 1,878 sequences.

The original-sequence scan determined paired hits. Two independent implementations agreed on the locations, strands, lengths, inserts and exact-match flags of 60,295 WC2 products for the 16S search and 402,763 for COI, including controls and repeated component hits. These are product counts across screening entries. Coverage counts each representative once per design.

<!-- page -->

## Table S1. Primer catalogue

Sequences are in synthesis orientation without adapters or indices. The marker and design follow the MiOyster prefix. The six single pairs contribute 12 rows. The final ten rows encode the five forward and five reverse components of COI SD-Mix.

| Design | Side | Sequence (5′–3′) | nt | Variants |
| --- | --- | --- | --- | --- |
| 16S S | F | AAAAGACCCCGTGCAACTTTG | 21 | 1 |
| 16S S | R | GCCTGTTATCCCCGGCGTA | 19 | 1 |
| 16S SD | F | ARAAGACCCCGTGCAACTTTG | 21 | 2 |
| 16S SD | R | GCCTGTTATCCCCGGCGTA | 19 | 1 |
| 16S XS | F | AGACCCCGTGCAACTTTG | 18 | 1 |
| 16S XS | R | CTTCTCCTATGATCGAATATAATCGG | 26 | 1 |
| 16S XSD | F | AGACCCCGTGCAACTTTG | 18 | 1 |
| 16S XSD | R | CTTCTCCTAKGATCGAATRTRATCGG | 26 | 8 |
| COI SD | F | ATGCTTCWAGTWGCAGAYATRC | 22 | 16 |
| COI SD | R | CYCCATGATARGAGTAAGTBGA | 22 | 12 |
| COI LD | F | TYAGGTCTCTTATTCGYTGRAG | 22 | 8 |
| COI LD | R | GGAGGGTARATTGTYCAYCC | 20 | 8 |
| COI SD-Mix | F1 | TAATGCTTCAAGTAGCAGAYATAC | 24 | 2 |
| COI SD-Mix | F2 | GCTTCWAGTAGCAGACATGC | 20 | 2 |
| COI SD-Mix | F3 | GCTTCAAGTWGCRGATATGC | 20 | 4 |
| COI SD-Mix | F4 | TTAATACTTYAAGTTGCAGATATGC | 25 | 2 |
| COI SD-Mix | F5 | ATACTTCAAGTAGCGGATATGC | 22 | 1 |
| COI SD-Mix | R1 | ACTCCRTGATAAGAGTAAGTYGA | 23 | 4 |
| COI SD-Mix | R2 | ACYCCATGATAAGAGTARGTTGA | 23 | 4 |
| COI SD-Mix | R3 | AAACRCCATGATAAGARTAAGTTGA | 25 | 4 |
| COI SD-Mix | R4 | CTCCATGRTAGGAGTAAGTKGA | 22 | 4 |
| COI SD-Mix | R5 | CCCGTGATAGGAGTAAGTTGA | 21 | 1 |

**Reading the catalogue.** The 22 identifiers represent 20 distinct sequences. The reverse sequence is shared by 16S S and SD. The forward sequence is shared by XS and XSD. R denotes A/G, Y denotes C/T, W denotes A/T, K denotes G/T and B denotes C/G/T. A D suffix indicates a degenerate design. XS, S and L are relative size classes.

The SD-Mix component numbers identify oligos. They do not prescribe one-to-one pairings. Each forward component was evaluated with each reverse component (Table S6). We evaluated the 16S and COI designs separately. Compatibility between markers in a multiplex reaction was not assessed.

<!-- page -->

## Table S2. Distinct COI SD-Mix sequences

The ten IUPAC components in Table S1 expand to 11 forward and 16 reverse sequences after deduplication. The source column identifies the component or components that encode each concrete oligo.

| Variant | Sequence (5′–3′) | Source |
| --- | --- | --- |
| Fv01 | ATACTTCAAGTAGCGGATATGC | F5 |
| Fv02 | GCTTCAAGTAGCAGACATGC | F2 |
| Fv03 | GCTTCAAGTAGCAGATATGC | F3 |
| Fv04 | GCTTCAAGTAGCGGATATGC | F3 |
| Fv05 | GCTTCAAGTTGCAGATATGC | F3 |
| Fv06 | GCTTCAAGTTGCGGATATGC | F3 |
| Fv07 | GCTTCTAGTAGCAGACATGC | F2 |
| Fv08 | TAATGCTTCAAGTAGCAGACATAC | F1 |
| Fv09 | TAATGCTTCAAGTAGCAGATATAC | F1 |
| Fv10 | TTAATACTTCAAGTTGCAGATATGC | F4 |
| Fv11 | TTAATACTTTAAGTTGCAGATATGC | F4 |
| Rv01 | AAACACCATGATAAGAATAAGTTGA | R3 |
| Rv02 | AAACACCATGATAAGAGTAAGTTGA | R3 |
| Rv03 | AAACGCCATGATAAGAATAAGTTGA | R3 |
| Rv04 | AAACGCCATGATAAGAGTAAGTTGA | R3 |
| Rv05 | ACCCCATGATAAGAGTAAGTTGA | R2 |
| Rv06 | ACCCCATGATAAGAGTAGGTTGA | R2 |
| Rv07 | ACTCCATGATAAGAGTAAGTCGA | R1 |
| Rv08 | ACTCCATGATAAGAGTAAGTTGA | R1 + R2 |
| Rv09 | ACTCCATGATAAGAGTAGGTTGA | R2 |
| Rv10 | ACTCCGTGATAAGAGTAAGTCGA | R1 |
| Rv11 | ACTCCGTGATAAGAGTAAGTTGA | R1 |
| Rv12 | CCCGTGATAGGAGTAAGTTGA | R5 |
| Rv13 | CTCCATGATAGGAGTAAGTGGA | R4 |
| Rv14 | CTCCATGATAGGAGTAAGTTGA | R4 |
| Rv15 | CTCCATGGTAGGAGTAAGTGGA | R4 |
| Rv16 | CTCCATGGTAGGAGTAAGTTGA | R4 |

One reverse sequence belongs to both R1 and R2. The thermodynamic calculation gives each distinct sequence equal weight within its direction. Equal amounts of the ten degenerate components would give a different distribution. Tables S1 and S2 describe two representations of the same mixture.

<!-- page -->

## Table S3. Thermodynamic screening

| Design | F / R forms | F Tm (°C) | R Tm (°C) | Max gap (°C) | Dimer (°C) |
| --- | --- | --- | --- | --- | --- |
| 16S S | 1 / 1 | 64.2 | 66.5 | 2.29 | 13.65 |
| 16S SD | 2 / 1 | 63.2–64.5 | 66.5 | 3.24 | 13.65 |
| 16S XS | 1 / 1 | 62.6 | 60.7 | 1.93 | 16.45 |
| 16S XSD | 1 / 8 | 62.6 | 58.4–63.9 | 4.22 | 14.68 |
| COI SD | 16 / 12 | 53.0–60.9 | 53.7–59.4 | 7.22 | 25.41 |
| COI LD | 8 / 8 | 54.8–60.8 | 55.1–60.7 | 5.86 | 15.59 |
| COI SD-Mix | 11 / 16 | 55.1–58.9 | 55.0–59.5 | 4.37 | 16.41 |

The main calculation used 50 mM monovalent ions, 2.5 mM divalent ions, 0.8 mM total dNTP and a nominal total of 500 nM per direction divided evenly among distinct sequences. The values are model settings. They do not specify validated cycling conditions. F and R columns span all concrete variants. Max gap is the greatest absolute difference across forward–reverse combinations. Dimer is the highest predicted dimer melting temperature among within-design oligo pairs. Heterodimers were assessed at the lower of the two variant concentrations.

Two sensitivity models used 1.5 mM divalent ions and 0.6 mM total dNTP, with 50 nM per variant or 200 nM per direction. Calculations used Primer3-py 2.4.0. The repository contains variant-level structure results and the individual model settings.

## Table S4. Indo-Pacific coverage

| Design | Exact | WC1 | WC2 | Eligible | Unknown | Pooled | Mean |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 16S S | 211 | 211 | 211 | 212 | 13 | 99.5% | 99.7% |
| 16S SD | 211 | 211 | 211 | 212 | 13 | 99.5% | 99.7% |
| 16S XS | 200 | 215 | 219 | 221 | 4 | 90.5% | 76.5% |
| 16S XSD | 216 | 219 | 219 | 221 | 4 | 97.7% | 96.5% |
| COI SD | 1499 | 1721 | 1874 | 1881 | 163 | 79.7% | 57.1% |
| COI LD | 581 | 958 | 1235 | 1240 | 804 | 46.9% | 34.0% |
| COI SD-Mix | 1776 | 1869 | 1876 | 1882 | 162 | 94.4% | 94.3% |

Exact, WC1 and WC2 are cumulative counts. Eligible includes unambiguous homologous windows or observed paired products as defined in the methods. Unknown records lack sufficient evidence. Pooled divides the exact count by the number of eligible records. Mean is the arithmetic mean of the ten per-label exact proportions, giving the same weight to each label.

On the common 16S S and XSD panel of 212 records, 206 matched both exactly, five matched only S, one only XSD and none failed both. On the common COI SD and SD-Mix panel of 1,881 records, the four counts were 1,474, 25, 301 and 81, respectively. On the common COI SD and LD panel of 1,238 records they were 522, 459, 57 and 200. These are paired comparisons within a marker. Independent 16S and COI fragment accessions were not joined.

<!-- page -->

## Table S5. Background fragment matches

| Design | Other n | WC2 | GT2 | Tal. n | WC2 | GT2 |
| --- | --- | --- | --- | --- | --- | --- |
| 16S S | 1041 | 1 | 106 | 57 | 57 | 57 |
| 16S SD | 1041 | 1 | 106 | 57 | 57 | 57 |
| 16S XS | 1041 | 1 | 1 | 57 | 0 | 47 |
| 16S XSD | 1041 | 1 | 1 | 57 | 0 | 56 |
| COI SD | 1766 | 3 | 5 | 100 | 1 | 2 |
| COI LD | 1766 | 3 | 3 | 100 | 44 | 45 |
| COI SD-Mix | 1766 | 3 | 44 | 100 | 1 | 9 |

Other n counts deduplicated fragments of other Ostreidae, excluding the target groups, DB1 and *Talonostrea*. Tal. n counts *Talonostrea* fragments. Each pair of match columns refers to the immediately preceding group. Some fragments lack one or both binding sites. Counts therefore describe matches observed in the scanned collection and cannot estimate the probability of excluding a background species.

The GT2 sensitivity model additionally admits G–T pairing, including at terminal bases. For 16S SD, this increased the count of other oyster fragments from one to 106. For short COI, changing from SD to SD-Mix left the WC2 count unchanged at three but increased the GT2 count from five to 44. Only the 16S S and SD designs produced GT2 matches among 436 complete non-ostreid references, with six matches each.

### Regional records and label conflicts

Eight Guangdong *Saccostrea* accessions (PQ459552.1–PQ459559.1) from Zhou et al. (2025) were evaluable at both 16S S and SD sites. Neither pair met WC2. The eight accessions represented seven distinct sequences because PQ459552.1 and PQ459553.1 were identical. For COI, PQ452111.1, PQ455391.1 and PQ455392.1 were evaluable with SD and SD-Mix but had no WC2 match. The LD interval was incomplete. These accession sets differ between markers.

The 16S fragments PV132361.1 and PV132372.1 had an indel at the XS reverse site. S matched both exactly. In the reverse direction, PQ999888.1 matched XS and XSD exactly but contained an insertion at the S reverse site. Such cases can be obscured by summaries restricted to complete mitogenomes.

DB1 (NC_018763.1) was retained under its deposited label. Its short COI insert also occurred among records labelled *M. dianbaiensis*. EMB07 is represented by AB971935.1 for COI and AB971994.1 for 16S. Other records that require caution include the entirely identical COI coding sequences from NC_056354.1 and KJ855241.1. These examples motivate checking accessions before assigning an environmental sequence to a single taxon.

<!-- page -->

## Table S6. All 25 COI SD-Mix pairings

Exact, WC1 and WC2 give counts among the 41 complete Indo-Pacific references. Atlantic and Other give WC2 counts among the two Atlantic and 45 other oyster references, respectively. All combinations retain the same 119-bp insert. The product length includes both primers.

| Pair | Product bp | Exact | WC1 | WC2 | Atlantic | Other |
| --- | --- | --- | --- | --- | --- | --- |
| F1 × R1 | 166 | 6 | 6 | 6 | 0 | 0 |
| F1 × R2 | 166 | 0 | 0 | 0 | 0 | 0 |
| F1 × R3 | 168 | 0 | 0 | 0 | 0 | 0 |
| F1 × R4 | 165 | 7 | 7 | 7 | 0 | 0 |
| F1 × R5 | 164 | 0 | 0 | 0 | 0 | 0 |
| F2 × R1 | 162 | 13 | 24 | 24 | 0 | 1 |
| F2 × R2 | 162 | 14 | 24 | 24 | 0 | 1 |
| F2 × R3 | 164 | 0 | 16 | 24 | 0 | 1 |
| F2 × R4 | 161 | 0 | 16 | 24 | 0 | 1 |
| F2 × R5 | 160 | 0 | 0 | 7 | 0 | 0 |
| F3 × R1 | 162 | 3 | 16 | 28 | 0 | 1 |
| F3 × R2 | 162 | 10 | 16 | 28 | 0 | 1 |
| F3 × R3 | 164 | 0 | 10 | 26 | 0 | 1 |
| F3 × R4 | 161 | 0 | 9 | 26 | 0 | 1 |
| F3 × R5 | 160 | 1 | 1 | 8 | 0 | 0 |
| F4 × R1 | 167 | 0 | 0 | 13 | 0 | 0 |
| F4 × R2 | 167 | 0 | 0 | 13 | 0 | 0 |
| F4 × R3 | 169 | 2 | 2 | 12 | 0 | 0 |
| F4 × R4 | 166 | 0 | 0 | 11 | 0 | 0 |
| F4 × R5 | 165 | 0 | 0 | 7 | 0 | 0 |
| F5 × R1 | 164 | 0 | 0 | 14 | 0 | 0 |
| F5 × R2 | 164 | 0 | 0 | 14 | 0 | 0 |
| F5 × R3 | 166 | 0 | 0 | 12 | 0 | 0 |
| F5 × R4 | 163 | 1 | 1 | 12 | 0 | 0 |
| F5 × R5 | 162 | 0 | 0 | 8 | 0 | 0 |

Rows overlap. The best individual component pair had 14 exact matches among 41 regional references. Taking the union across all 25 pairings gave 41. No single pairing should be interpreted as the entire mixture. Figs. S9–S33 show each pairing at nucleotide resolution.

<!-- page -->

## Table S7. Selected comparisons on complete genomes

| Comparator | Marker | Core exact | Core WC2 | Other exact | Other WC2 |
| --- | --- | --- | --- | --- | --- |
| WP16S_v1 | 16S | 42 | 43 | 1 | 13 |
| Global16S_v1 | 16S | 43 | 43 | 13 | 13 |
| Gense2021 | 16S | 43 | 43 | 13 | 45 |
| MollCOI154 | COI | 0 | 0 | 0 | 0 |
| MollCOI253 | COI | 0 | 0 | 0 | 0 |
| UniMinibar | COI | 0 | 0 | 0 | 0 |

The denominators are 43 core and 45 other oyster records. WP16S_v1 and Global16S_v1 are the initial 16S designs. Other comparators were taken from Gense et al. (2021), Shi et al. (2024) and Meusnier et al. (2008). We applied identical size and mismatch filters to their sequences. A zero under this screen does not imply experimental failure under the conditions described by the original authors.

## Supplementary figure guide

**Fig. S1** reports paired WC2 matches for the same label groups and denominators as Fig. 2. **Figs. S2–S7** show 16S S, SD, XS and XSD followed by COI SD and LD. **Fig. S8** combines the 25 COI SD-Mix components in one matrix. **Figs. S9–S33** show F1 × R1 through F5 × R5 in forward-major order. A separate matching atlas reproduces Figs. S2–S33.

For each window we selected one representative per label with an unambiguous projected interval, prioritising complete references, then assemblies and then fragments. Within strata we preferred RefSeq, followed by longer records and accession order. The five comparison rows are fixed accessions for DB1, *T. talonata*, *A. plicatula*, *S. glomerata* and *O. edulis*. A projected interval unavailable for plotting is labelled NA, even if a whole-record scan could establish the absence of a WC2 product. The plates illustrate site variation and do not estimate species coverage.

Binding sites are displayed in the direction of the corresponding oligonucleotide. Substitution counts compare each template base with the set allowed by the primer code. A mismatch within the final three bases fails WC2 regardless of the total count. In the plates, WC2 labels non-exact matches passing this rule. In the numerical tables, WC2 includes exact matches. Every displayed positive template and each displayed call were checked against the original paired scans.

**Supporting files.** The project provides the paired primer catalogue, separate variant list, accession-level scan outputs, shared insert tables, exact query scripts and a JSON file with the templates and mismatch positions for each plate. Citations in this supplement refer to the main article.

<!-- page -->

## Fig. S1. Compatible matches allowing substitutions

![WC2 matches](figures/FigS1_WC2.png)

**Fig. S1.** Numbers of paired WC2 matches divided by the number of evaluable reference sequences. Compared with Fig. 2, the largest gains include labels with little exact support for COI. For example, *M. dianbaiensis* has zero exact matches with COI SD but 13/13 under WC2. Neither short COI design matches the two Atlantic species under this rule. COI LD matches all 88 evaluable Atlantic sequences under WC2, although none match exactly.

The ten Indo-Pacific labels occupy the first block. The Atlantic block contains *C. tulipa* and *C. virginica*. The last block contains the four extension labels, with *C. mangle* unavailable for COI. Each cell refers to its own window. The same individual may be represented by more than one record.

**Atlas navigation.** The following plates are indexed by figure and assay in the repository. In the stand-alone atlas, plate 01 is Fig. S2. Plate 07 summarises the mixture, and plates 08–32 show the component pairings. The exact matches displayed for selected examples do not establish experimental amplification.

[Download the matching atlas](Matching_atlas.pdf) · [Browse individual plates](matching/README.md)
