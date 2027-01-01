# Supporting Information S1

**MiOyster, a set of PCR primers for metabarcoding environmental DNA from cupped oysters: in silico matches to over 99% of evaluable target records**

Fei Xia, The University of Tokyo, Japan. [xf@g.ecc.u-tokyo.ac.jp](mailto:xf@g.ecc.u-tokyo.ac.jp)

## S1 Reference selection and primer definitions

We used the SINTAX species-level UNIQ files for mitochondrial lrRNA and CO1 from MIDORI2 GB275. Target labels combined the genera *Crassostrea* and *Magallana* with the epithets listed in Data S1. We retained original database labels. For example, *C. brasiliana* and *C. tulipa* remain separate entries in Fig. S1. An occurrence under two labels alone does not establish that two biological species share a mitochondrial haplotype.

The original MiOyster reference panel served as an additional check. We used one representative per retained group of identical sequences in the project manifest. The 43 complete target mitogenomes represented 11 labels in the original panel. We used the same accession versions for all four pairs (Data S1, file S21). The two data sources share accessions. We retained the original panel labels for this comparison and the database labels for the MIDORI2 analysis.

**Table S1.** The four selected MiOyster pairs and the two alternative COI pairs. F and R denote primer suffixes _F and _R (e.g. COI-SD_F and COI-SD_R). The last columns give the number of variants, melting temperature range in °C and reference product length.

| Pair | Primer | Sequence (5′–3′) | Variants | Tm (°C) | bp |
| --- | --- | --- | ---: | ---: | ---: |
| 16S-S | F | AAAGACCCCGTGCAACTTTG | 1 | 63.7 | 148 |
| 16S-S | R | GGCGTAACTTCTCCTATGATCGA | 1 | 63.8 | 148 |
| 16S-SD | F | GACCCCGTGCAACTTTG | 1 | 61.0 | 143 |
| 16S-SD | R | CGTARCTTCTCCTWKGATCGA | 8 | 55.9–60.8 | 143 |
| COI-SD | F | AAYGCATTTAGATTTTGRRT | 8 | 48.3–55.2 | 143 |
| COI-SD | R | GCAAGGTCYATRCARAC | 8 | 48.1–57.0 | 143 |
| COI-LD | F | AGRTCTCTTATTCGYTGRAG | 8 | 51.5–57.9 | 284 |
| COI-LD | R | ATTGTYCATCCTGCBCC | 6 | 52.9–59.2 | 284 |
| SD-alt | F | AYGCATTTAGATTYTGRGT | 8 | 49.0–55.6 | 142 |
| SD-alt | R | GCAAGGTCYATRCARAC | 8 | 48.1–57.0 | 142 |
| LD-alt | F | ATGCTTSAAGTRGCRGA | 8 | 51.2–57.8 | 269 |
| LD-alt | R | CCYCCAACWGATCGYAT | 8 | 51.1–58.0 | 269 |

We used Primer3-py 2.4.0 with a nominal concentration of 500 nM per direction divided equally among the variants. Calculations assumed 50 mM monovalent cations, 2.5 mM divalent cations and 0.8 mM dNTPs. The largest predicted difference between forward and reverse variants was 0.09 °C for 16S-S, 5.08 °C for 16S-SD, 8.61 °C for COI-SD and 7.78 °C for COI-LD.

The sequence catalogue contains eight oligonucleotides. SD-alt and LD-alt are comparison pairs and are excluded from the primary FASTA file. SD-alt shares its reverse primer with COI-SD.

## S2 Target coverage and primer selection

**Table S2.** Reference positions and target matches. Positions run in the 5′ to 3′ direction of each primer. The last column counts target records without an evaluable window or a qualifying product.

| Pair | Forward site | Reverse site | Evaluable | Matched | Unknown |
| --- | --- | --- | ---: | ---: | ---: |
| 16S-SD v1 | 17546–17566 | 17707–17689 | 272 | 270 | 37 |
| 16S-S | 17547–17566 | 17694–17672 | 274 | 273 | 35 |
| 16S-SD | 17550–17566 | 17692–17672 | 274 | 273 | 35 |
| SD-screen | 335–353 | 494–475 | 2,224 | 1,912 | 164 |
| LD-screen | 178–197 | 469–451 | 1,561 | 1,555 | 827 |
| COI-SD | 370–389 | 512–496 | 2,226 | 2,210 | 162 |
| COI-LD | 178–197 | 461–445 | 1,561 | 1,552 | 827 |

We aligned 16S records to bases 17,340–17,790 of NC_001276.1. We required both ends of each primer site to map, at least 65% identity across the reference interval and an unambiguous product of 70–450 bp. For COI we used the first 810 coding bases of KJ855241.1 and required an unambiguous base at each projected reference position within the window. A qualifying product in the direct search also established evaluability.

We first varied binding sites near earlier matches. For the final COI search we considered primer lengths of 16–29 nucleotides, prioritising inserts of 84–166 bp and 202–309 bp. We retained candidates on the basis of target retention, exact matches, non-target matches, degeneracy and predicted melting temperature. We then screened the shortlisted pairs against the full database. This heuristic search did not enumerate all possible oligonucleotides.

**Table S3.** Changes in the union of COI matches relative to the two intermediate screening pairs. Each row counts a record only once. A lost record can be either an evaluable mismatch or an unknown in the revised windows.

| Combination | Matched | Lost | Gained | Unknown losses | Exact |
| --- | ---: | ---: | ---: | ---: | ---: |
| Screening pairs | 2,102 | — | — | — | 1,585 |
| SD and LD | 2,224 | 0 | 122 | 0 | 1,601 |
| SD-alt and LD-alt | 2,221 | 5 | 124 | 3 | 1,616 |

The original v1 COI pairs matched 2,050 records together. The selected pairs retained all of these records as well as all screening matches under the two-mismatch rule. Among previously exact matches to the screening pairs, 66 were no longer exact for either selected pair. In the 2,226 records evaluable for both combinations, matches rose from 2,102 to 2,222. The remaining two gains came from newly evaluable records.

## S3 Non-target matches and sensitivity to scoring

**Table S4.** Non-target records under the primary rule. The other Ostreidae column excludes the two focal genera and *Talonostrea*. Records from the focal genera outside the target list are shown separately and excluded from the non-target total.

| Pair | *Talonostrea* | Other Ostreidae | Other families | Other focal records |
| --- | ---: | ---: | ---: | ---: |
| 16S-SD v1 | 58 | 2 | 10 | 48 |
| 16S-S | 0 | 2 | 1 | 14 |
| 16S-SD | 0 | 2 | 1 | 14 |
| SD-screen | 1 | 4 | 0 | 38 |
| LD-screen | 45 | 5 | 0 | 37 |
| COI-SD | 1 | 4 | 0 | 38 |
| COI-LD | 1 | 3 | 0 | 31 |
| SD-alt | 1 | 4 | 0 | 38 |
| LD-alt | 1 | 4 | 0 | 44 |

All 46 records that matched LD-screen but failed to match COI-LD were evaluable for the revised window. Of these, 44 were labelled *Talonostrea*. Both 16S pairs matched the same three non-target records. Two belonged to Ostreidae and one to Ellobiidae. All three shared an insert with a target record labelled *M. gigas*.

**Table S5.** Full-library non-target counts under three rules. The last three rows are unions of the two indicated COI pairs.

| Pair or combination | Standard | Allow G–T | No terminal constraint |
| --- | ---: | ---: | ---: |
| 16S-SD v1 | 70 | 1,220 | 1,205 |
| 16S-S | 3 | 41 | 396 |
| 16S-SD | 3 | 49 | 1,156 |
| COI-SD | 5 | 20 | 6 |
| COI-LD | 4 | 362 | 17 |
| SD-alt | 5 | 20 | 6 |
| LD-alt | 5 | 130 | 77 |
| Screening pairs | 51 | 350 | 118 |
| SD and LD | 5 | 378 | 19 |
| SD-alt and LD-alt | 5 | 145 | 77 |

The standard rule permits up to two mismatches per primer and requires matching at each of the three terminal bases. In the G–T analysis, a primer G opposite A in a template written in primer orientation, or T opposite C, counts as compatible. In the third analysis we allowed mismatches at the terminal bases and kept the original pairing rules. We changed one condition at a time.

## S4 Barcode sharing and reference identity

**Table S6.** Distinct inserts among all matching target records and among the COI records matched by both pairs. A shared insert occurs under two or more target labels. The last column counts inserts carrying both *M. gigas* and *M. angulata* labels.

| Panel | Pair | Records | Distinct | Shared | Both labels |
| --- | --- | ---: | ---: | ---: | ---: |
| All | 16S-S | 273 | 58 | 5 | 1 |
| All | 16S-SD | 273 | 58 | 5 | 1 |
| All | COI-SD | 2,210 | 220 | 10 | 3 |
| All | COI-LD | 1,552 | 360 | 12 | 2 |
| Common | COI-SD | 1,538 | 171 | 8 | 3 |
| Common | COI-LD | 1,538 | 358 | 12 | 2 |

### Comparison on the same mitogenomes

All four pairs matched the same 43 complete target mitogenomes under the primary rule. Exact matches numbered 37 for 16S-S, 43 for 16S-SD, 21 for COI-SD and 14 for COI-LD. With up to one mismatch per primer the counts were 43, 43, 40 and 36. Both 16S pairs yielded the same 14 distinct inserts. COI-SD and COI-LD yielded 17 and 20. Every insert carried a single label in this panel.

### Representative inserts

We selected the most frequent insert for each target label, using all 273 matching 16S records and the common COI panel. Ties were resolved by lexicographic sequence order and then by database identifier. The two 16S pairs yielded identical inserts on all 273 matched records (Data S1, S22), so we used a single representative set for both. For the six matrices in Fig. 4 we grouped the representatives by genus and sorted them by specific epithet. The three panels for each genus represent different regions and can select different records for the same label.

### Identical target and non-target windows

We inspected raw sequences to confirm that identical projected windows occurred as continuous strings. Four records labelled *Alectryonella plicatula* (MW143047), *Saccostrea palmula* (OQ709476), *Ostrea denselamellosa* (PX417281) and *Talonostrea talonata* (PX417284) matched target records across COI positions 178–591. A fifth record labelled *Saccostrea cuccullata* (MZ686563) differed from the closest short-window target at position 456 within positions 335–591. We retained the source labels throughout.

### Nucleotide frequency plots

For each marker we plotted at most two records per target label. We prioritised records with the fewest missing positions across the plotted window and broke ties by database identifier. The frequencies in Fig. 1 include all 274 evaluable 16S records. Fig. 2 uses the 1,558 target records with an unambiguous base at every projected coordinate from 178 through 512. The 1,558 records in Fig. 2 span both windows, regardless of primer compatibility. The 1,538 records in the common COI insert analysis matched both pairs. For each plotted base, the denominator is the full corresponding projection panel, including gaps. Positions inserted relative to the reference were omitted.

## S5 Coverage by reference label

![Label-level coverage](figures/FigS1.png)

**Fig. S1.** Fraction of evaluable records matched within each reference label under exact matching (A), up to one mismatch (B) and up to two mismatches (C) per primer. Each n gives the denominator for the pair to its right. Values are percentages. Dashes indicate absence from the COI panel.

## S6 Comparison with external barcode primers

We transcribed the oyster pair in Table 2 of Gense et al. (2021), the three pairs in Table 5 of the Noosa project report (McDougall and Walker 2021) and the four new 16S and COI pairs in Table 1 of Shi et al. (2024). Gense-Oys is our shorthand for the oyster row. We excluded adapters and retained the published IUPAC codes, including degeneracies above the MiOyster design limit. The external pairs are separate from the MiOyster FASTA.

**Table S7.** Target records matched across the full libraries. Product lengths are nominal or reference lengths. All 309 target records for 16S and 2,388 for COI were searched, including partial records. WC1 and WC2 are cumulative counts. The final columns count target labels, distinct inserts and inserts shared among labels under WC2. Counts depend on the number of matched records.

| Pair | bp | Exact | WC1 | WC2 | Labels | Inserts | Shared |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16S-S | 148 | 193 | 273 | 273 | 18 | 58 | 5 |
| 16S-SD | 143 | 270 | 273 | 273 | 18 | 58 | 5 |
| Gense-Oys | 150 | 274 | 276 | 276 | 17 | 32 | 3 |
| Ostreid_16S | 317 | 177 | 242 | 242 | 16 | 66 | 3 |
| Moll16S | 228 | 0 | 0 | 0 | 0 | 0 | 0 |
| COI-SD | 143 | 1,281 | 1,837 | 2,210 | 17 | 220 | 10 |
| COI-LD | 284 | 323 | 1,165 | 1,552 | 17 | 360 | 12 |
| COI_oys | 356 | 0 | 0 | 109 | 5 | 64 | 1 |
| COI_sacc | 356 | 0 | 1 | 1 | 1 | 1 | 0 |
| MollCOI154 | 154 | 0 | 0 | 0 | 0 | 0 | 0 |
| MollCOI253 | 253 | 0 | 0 | 0 | 0 | 0 | 0 |
| MollCOI255 | 255 | 0 | 0 | 0 | 0 | 0 | 0 |

**Table S8.** Non-target records in the full marker libraries. The first three columns partition WC2 hits. Other oysters exclude the focal genera and *Talonostrea*. GT2 allows G–T pairing and Free removes only the terminal constraint. Both changes are relative to WC2.

| Pair | Talonostrea | Other oysters | Other families | WC2 | GT2 | Free |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 16S-S | 0 | 2 | 1 | 3 | 41 | 396 |
| 16S-SD | 0 | 2 | 1 | 3 | 49 | 1,156 |
| Gense-Oys | 57 | 1,098 | 73 | 1,228 | 4,830 | 1,383 |
| Ostreid_16S | 57 | 1,010 | 0 | 1,067 | 1,071 | 1,067 |
| Moll16S | 0 | 0 | 576 | 576 | 619 | 596 |
| COI-SD | 1 | 4 | 0 | 5 | 20 | 6 |
| COI-LD | 1 | 3 | 0 | 4 | 362 | 17 |
| COI_oys | 0 | 47 | 35,854 | 35,901 | 103,778 | 38,421 |
| COI_sacc | 0 | 46 | 5,978 | 6,024 | 53,560 | 6,989 |
| MollCOI154 | 0 | 0 | 2,900 | 2,900 | 258,662 | 14,090 |
| MollCOI253 | 0 | 0 | 126 | 126 | 4,601 | 671 |
| MollCOI255 | 0 | 0 | 97 | 97 | 976 | 22,396 |

The target list was constant across all pairs. A non-target match can fall within the original scope of a broad assay. For example, 573 of the 576 Moll16S matches were assigned to Pectinidae. These counts do not estimate read proportions or assay performance in the original applications.

## S7 Matched panels and diagnostic assays

### Common reference panels

We used the same 43 complete target mitogenomes for all twelve barcode pairs (Data S1, S26). For comparisons within MIDORI2 we restricted the target panel to records with all four oyster windows mapped using the projection criteria in S2. A hit alone did not establish eligibility. The 16S windows on NC_001276.1 were 17,547–17,694 (16S-S), 17,550–17,692 (16S-SD), 17,420–17,565 (Gense-Oys) and 17,392–17,708 (Ostreid_16S). The COI windows on KJ855241.1 were 370–512 (COI-SD), 178–461 (COI-LD) and 445–800 for both Noosa pairs. The latter coordinates describe the homologous interval, irrespective of primer mismatches.

The intersections contained 248 and 57 records, respectively. Exact matches in the order above were 173, 246, 247 and 177 for 16S and 26, 13, 0 and 0 for COI. We did not assign windows to the four broad mollusc assays. We report their full-library counts and mitogenome matches. For any pair, an unmatched partial record may lack the required sequence.

### Species-specific PCR

Wang and Guo (2008) used product lengths to identify five oyster species. We evaluated the five inner COI reverse primers individually with LCO1490 (Folmer et al. 1994). Wang and Guo cite Folmer for the outer primers but do not print the forward sequence in Table 2. LCO1490 is therefore an explicit assumption. We retained the intentional substitutions at the penultimate position in four primers, omitting the alternative bases in parentheses. We extended the upper product limit from 450 to 600 bp for this separate screen to include the 546-bp product. Nuclear 28S lies outside the mitochondrial libraries.

**Table S9.** Separate diagnostic sensitivity check. T counts matches to the entire cupped oyster target list and B counts matches to the defined background. Neither count measures identification of the intended species.

| Reverse ID | bp | T WC2 | T GT2 | T Free | B WC2 | B GT2 | B Free |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| COCar183r | 183 | 0 | 0 | 0 | 0 | 0 | 0 |
| COCan222r | 222 | 0 | 0 | 1 | 0 | 32 | 3 |
| COCgi269r | 269 | 0 | 0 | 4 | 0 | 0 | 1 |
| COChk387r | 387 | 0 | 0 | 0 | 0 | 9 | 0 |
| COCsi546r | 546 | 0 | 0 | 1 | 0 | 0 | 0 |

The terminal rule conflicts with the deliberate mismatches in these primers. Removing it recovered six target record–pair matches. This comparison omits multiplex competition and product-size discrimination. Zero WC2 matches do not contradict the published species identifications.

### Data and checks

S23 identifies every pair and source. S24–S30 contain the summaries, individual records and mapped intervals. Repeating the search for the four MiOyster pairs reproduced the previous target states and non-target counts. S27 retains records matched under any of the five rules. S25 also includes all target records without a match.

## S8 Reference labels in the full libraries

![Target matches by label for MiOyster and external primers](figures/FigS2.png)

**Fig. S2.** Numbers of target records matched under WC2 by 16S (A) and COI (B) primers. Colour gives the fraction of all records under that label, including fragments. The n column includes records lacking one or both sites. Fig. S1 instead uses pair-specific evaluable records. Bold primer names identify MiOyster. Source data are in S28.
