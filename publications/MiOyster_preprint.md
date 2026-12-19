# MiOyster: in silico evaluation of 16S and COI primers for cupped oyster eDNA metabarcoding

**Fei Xia**

Department of Integrated Bioscience, Graduate School of Frontier Sciences, The University of Tokyo, Kashiwa 277-8561, Chiba, Japan

Correspondence to Fei Xia · xf@g.ecc.u-tokyo.ac.jp

## Abstract

Cupped oysters can be difficult to distinguish on shell characters alone. Environmental DNA surveys face a second problem. Primers that match many available sequences may still miss entire species, and the amplified sequence may carry more than one species name. We evaluated four mitochondrial 16S primer pairs, two cytochrome c oxidase subunit I (COI) pairs and a short COI primer mixture for *Crassostrea* sensu lato. We compared all seven designs on the same 90 complete oyster mitogenomes and assessed additional public sequences separately for each marker. The 162-bp 16S SD pair matched both sites exactly in all 43 core mitogenomes and in 282 of 283 evaluable records across 16 target labels. For short COI, the single pair matched 79.7% of evaluable Indo-Pacific records exactly, but the mean across ten equally weighted species labels was 57.1%. The mixture raised these values to 94.4% and 94.3%. On 1,881 records evaluable for both short COI designs, 301 matched only the mixture exactly and 25 matched only the single pair. A longer COI insert separated *Magallana gigas* and *M. angulata* by 6–9 bases on complete genomes, yet two insert sequences carried both names in the expanded library. These results identify candidates for experimental comparison and show why primer compatibility and taxonomic assignment require separate evaluation.

**Keywords** Environmental DNA · Ostreidae · *Crassostrea* · *Magallana* · mini-barcodes · primer bias

## Introduction

An oyster reef can contain several species whose shells reflect the substrate and growth conditions as well as ancestry. Molecular surveys have revised identifications in regions where the dominant species seemed well established. For example, barcoding identified the common cupped oyster in Taiwan as *Crassostrea angulata* rather than *C. gigas* (Hsiao et al. 2016). Surveys of Guangdong reefs have used both 16S and COI to examine local diversity (Zhou et al. 2025). An environmental survey needs to recover this diversity while retaining enough sequence information to distinguish the taxa of interest.

<!-- page -->

Metabarcoding changes the unit of observation. A sequence from a voucher can be traced to an individual animal. An environmental sequence may instead be compatible with several reference labels and has no shell available for re-examination. Short mitochondrial markers have been developed for degraded DNA and for taxon-focused environmental surveys (Meusnier et al. 2008, Miya et al. 2015). Bivalve assays developed for food authentication and broader molluscan eDNA assays provide useful comparators, although their target communities differ from those of an oyster reef (Gense et al. 2021, Shi et al. 2024).

Three choices complicate marker selection. First, the number of public records varies greatly among taxa. A primer can score well on a pooled collection while matching few sequences of a less frequently sampled species. Second, altering a primer can change both its compatibility with target templates and its ability to exclude other oysters. Third, extra variable sites inside a longer amplicon may appear diagnostic when only a few complete genomes represent the species.

We therefore asked how estimates of primer coverage change when each label receives equal weight, how the treatment of terminal mismatches affects non-target matches, and whether the separation between *M. gigas* and *M. angulata* on complete genomes persists when partial sequences are added. MiOyster provides the alignments, reference labels and accession-level outcomes needed to examine each question separately.

## Materials and methods

### Reference sequences and taxonomic scope

We used *Crassostrea* sensu lato to include species recorded as *Magallana*. We retained the source name and accession.version for each sequence. For analysis, *C. madrasensis* and *C. iredalei* were grouped with *M. bilineata*, and *C. brasiliana* with *C. tulipa*. These groupings define the reporting units in this study. We made no taxonomic revisions. We retained *Crassostrea* sp. DB1 separately despite its similarity to some *M. dianbaiensis* records. The latter species was represented by fragments, including a paired set of marker records from specimen EMB07 (Sekino et al. 2015).

We retrieved records from NCBI Nucleotide and combined them with previously curated marine backgrounds. The frozen 19 December 2026 snapshot contains 7,576 accessions screened for the 16S analysis and 10,309 for COI. These totals include comparison and audit records. We kept complete genomes, additional assemblies and fragments in separate strata. Within each stratum we collapsed identical full sequences with the same analysis label, preferring RefSeq and then accession order. Identical sequences with different labels remained visible. We isolated records with conflicting names or insufficient annotation from the principal fragment analyses (Supplementary Methods).

<!-- page -->

### Matched reference panels

Of 114 accepted complete oyster mitogenomes, 90 remained after deduplication. We confirmed that accession, sequence digest, analysis label and group agreed between markers. The Indo-Pacific set contained 41 mitogenomes from nine named species. Adding *C. tulipa* and *C. virginica*, each represented by one mitogenome, gave a core set of 43. The remaining 47 comprised 45 other oysters, one *Talonostrea talonata* and DB1. The expanded panel added *M. dianbaiensis* to the Indo-Pacific set and four extensions to the core list (Fig. 2). We found no eligible COI reference for *C. mangle*.

### Primer windows and candidate selection

We examined two overlapping 16S windows on *M. gigas* NC_001276.1. For each, the standard and degenerate versions had the same endpoints (Fig. 1). We compared 70 entries including initial designs, published controls and local alternatives. The S and SD versions differ at forward position 2. The XS and XSD versions differ at three positions in the reverse primer.

![Reference windows](figures/Fig1_windows.png)

**Fig. 1.** Positions of the five design groups. Coordinates are one-based and inclusive on the stated reference. Arrows point toward the primer 3′ ends. The COI mixture spans the outermost boundaries shown, with all component pairs retaining the same 119-bp insert. Scales differ between panels.

For COI we extracted annotated coding sequences with Biopython (Cock et al. 2009), joined features crossing circular sequence origins and aligned them with MAFFT v7.526 (Katoh and Standley 2013). We projected fragments onto the first 810 coding bases of KJ855241.1. Initial ranking considered the mean and minimum compatibility across labels, exact matches, non-target matches, degeneracy and melting temperatures. A second search incorporated recurrent binding-site variants. We examined 168 pair entries, including a repeated comparison, four published controls and all 25 pairings of five forward and five reverse components. We used Primer3 for thermodynamic calculations on concrete oligonucleotide variants (Untergasser et al. 2012). Candidate selection and evaluation used overlapping records.

<!-- page -->

### Paired matching and evaluable records

Following the distinction between barcode coverage and resolution in computational evaluations (Ficetola et al. 2010), we first scanned both strands of each original sequence for inward-facing primer sites. We allowed products of 70–450 bp including primers, with unambiguous template bases and no gaps. For circular references, a product could cross the origin once. An exact match required IUPAC compatibility at every position on both sides. WC1 and WC2 permitted up to one or two substitutions per primer, respectively, with all three terminal 3′ bases compatible. We also tested WC2 without the terminal constraint and a model allowing G–T pairing with that constraint retained. An independent Python search checked the exact and WC2 product lists from the C++ scanner.

A complete reference always entered the denominator. For partial sequences we required either an observed WC2 product or sufficient aligned sequence to assess the homologous interval (Supplementary Methods). A short fragment lacking a site and yielding no product was unresolved. For the COI mixture, a record counted once if any component pair matched. We compared the two short COI designs on their intersection of evaluable records. This prevents differences in reference availability from being interpreted as gains in primer compatibility.

### Weighting and sequence resolution

For each design we divided the number of records with an exact match by the number evaluable. We also calculated this proportion separately for each of the ten Indo-Pacific labels and took their unweighted arithmetic mean. We report descriptive contrasts because records may come from the same specimen or population, and the design panel overlaps the evaluation panel.

We removed both primer sites from WC2 products and grouped identical inserts within each assay, retaining all associated labels. For complete genomes we calculated the number of differing positions in each equal-length comparison between the eight *M. gigas* and six *M. angulata* accessions. We then searched the expanded libraries for identical inserts carrying both labels. We linked markers only through the same complete-genome accession.

## Results

### Matching on complete mitogenomes

The nondegenerate 16S S primer pair matched all 41 Indo-Pacific mitogenomes exactly. The A/G degeneracy in SD added the single remaining Atlantic match, bringing the total from 42 to 43. In the shorter window, XSD increased the exact count from 37 to 41 of the 41 Indo-Pacific records. Neither short-window pair matched the two Atlantic mitogenomes under WC2. The short COI mixture matched all 41 regional records exactly, compared with 35 for the single pair. COI LD matched 20 core records exactly and all 43 under WC2 (Table 1).

<!-- page -->

**Table 1.** Compatibility on the same complete mitogenomes. The Atlantic records are included in the core. The other-oyster column excludes DB1 and *Talonostrea*. Values are counts of matching records.

| Design | Product bp | Insert bp | Exact / 41 | Exact / 43 | WC2 / 43 | Other WC2 / 45 |
| --- | --- | --- | --- | --- | --- | --- |
| 16S S | 162 | 122 | 41 | 42 | 43 | 1 |
| 16S SD | 162 | 122 | 41 | 43 | 43 | 1 |
| 16S XS | 139 | 95 | 37 | 37 | 41 | 1 |
| 16S XSD | 139 | 95 | 41 | 41 | 41 | 1 |
| COI SD | 163 | 119 | 35 | 35 | 41 | 1 |
| COI LD | 295 | 253 | 20 | 20 | 43 | 2 |
| COI SD-Mix | 160-169 | 119 | 41 | 41 | 41 | 1 |

### Variation among species labels

Across the expanded panel, 16S SD matched 282 of 283 evaluable sequences exactly, with 16 additional sequences unresolved. The single exception was *M. bilineata* PQ999888.1. The reverse site contained an insertion relative to the S window. Both XS and XSD matched that record exactly. On the 212 Indo-Pacific records evaluable for both S and XSD, 206 matched both exactly, five matched S alone and one matched XSD alone.

![Species-level compatibility](figures/Fig2_exact.png)

**Fig. 2.** Exact paired matches by label among evaluable complete references, assemblies and fragments. The first ten rows are the Indo-Pacific group, followed by two Atlantic labels and four extensions. NA indicates absent reference coverage. The denominator changes with the window. Fig. S1 reports the corresponding WC2 counts.

<!-- page -->

### Sequence weighting and the short COI mixture

COI SD matched 1,499 of 1,881 Indo-Pacific records exactly (79.7%). Its mean across ten labels was 57.1% (Fig. 3A). *M. sikamea* alone accounted for 716 of the 1,881 records and 666 exact matches. Three labels had no exact matches with the single pair. The mixture matched 177/195 *M. bilineata*, 12/13 *M. dianbaiensis* and 7/7 *M. nippona* records exactly. Across its own evaluable set the mixture yielded 1,776/1,882 exact matches (94.4%) and a mean of 94.3% across labels.

On the 1,881 records common to both designs, 1,474 matched both exactly, 301 matched only the mixture, 25 matched only the single pair and 81 matched neither. The net difference was 276 records, or 14.7 percentage points. Under WC2 the corresponding totals were 1,874 for the single pair and 1,875 for the mixture. Thus most of the difference between these designs involved the number of mismatches at sites already recoverable under WC2.

![Coverage and sensitivity](figures/Fig3_tradeoffs.png)

**Fig. 3.** (A) Exact compatibility weighted by records or equally across ten Indo-Pacific labels. Symbols are offset vertically for visibility. (B) Numbers of other oyster mitogenomes with a paired product. GT2 permits G–T pairing. Free permits two substitutions per primer without requiring compatible terminal bases.

### Non-target sequences

Each design except COI LD matched one of the 45 other oyster mitogenomes under WC2. LD matched two. Removing the terminal restriction raised the 16S S count from one to 13 and the SD count from one to 45 (Fig. 3B). Both 16S S and SD also matched all 57 *Talonostrea* fragments exactly. XSD matched none of those fragments under WC2 but matched 56 under GT2. No design yielded a WC2 product among 436 complete references outside Ostreidae.

<!-- page -->

### Divergence within inserts and conflicts among labels

Across 48 comparisons of complete *M. gigas* and *M. angulata* mitogenomes, both 16S windows differed at two or three positions. Short COI inserts differed at one or two positions. The longer COI LD window yielded six differences in 28 comparisons, seven in 14, eight in four and nine in two. None of the 48 comparisons produced identical inserts for any design (Fig. 4A).

![Sequence resolution](figures/Fig4_identity.png)

**Fig. 4.** (A) Hamming distances between the eight *M. gigas* and six *M. angulata* complete references, with a count for each distance in nucleotides. (B) Distinct inserts in all eligible WC2 products, including non-targets. Shared counts include unresolved labels. G + A is the subset carrying both focal names.

Adding fragments changed the interpretation. Three distinct inserts in each short COI library and two in the LD library carried both *M. gigas* and *M. angulata* labels (Fig. 4B). Neither 16S window contained this particular label combination. Other conflicts remained. One 16S SD insert was associated with *M. gigas*, *Alectryonella plicatula* and *Saccostrea palmula*. The entire annotated 1,617-bp COI sequence of NC_056354.1, labelled *A. plicatula*, was identical to that of *M. gigas* KJ855241.1.

The sole 16S reference for *C. mangle*, PQ667772.1, matched SD exactly. Its insert also occurred under *C. rhizophorae* and *C. praia*. The record lay near a sequence boundary and was excluded by a sensitivity check requiring at least five flanking nucleotides. This left no evidence for that label in the restricted set. Consequently, a complete match to all 16 labels in the expanded set depends in part on a single record with a shared insert.

<!-- page -->

## Discussion

### What a pooled percentage obscures

The strongest contrast between the short COI designs emerged when the unit of comparison changed. With the single pair, nearly four out of five evaluable Indo-Pacific records had two fully compatible sites. A researcher interested in each species equally would obtain a much less favourable summary. The ten-label mean fell by 22.6 percentage points because the most frequently represented species included several of the best-matching taxa. A field survey cannot assume that the frequency of a label in a public database reflects its abundance in seawater.

The mixture reduced this discrepancy without changing the retained sequence. Its main advantage was the recovery of exact binding-site matches in lineages poorly represented by the single pair. The difference largely disappeared when the mismatch allowance increased. This comparison isolates the role of primer-site variation more clearly than a comparison between amplicons at different positions. It also defines a question for experimental tests. Do the reductions in mismatch count translate into more even recovery of templates when component concentrations and competition are considered? Invertebrate mock communities have demonstrated that primer bias can substantially affect read abundance (Elbrecht and Leese 2015). An aggregate match across 25 possible pairings cannot answer that question.

### Terminal rules and the scope of enrichment

A single-base change in the 16S forward primer increased exact compatibility with Atlantic targets. Its effect on the background depended on the assumed behaviour of the 3′ end. Under the terminal rule, S and SD produced the same number of matches among the 45 other oysters. Without that rule, the background count for SD reached the entire panel. The observed contrast provides a reason to include related oysters in validation, especially where multiple genera co-occur. A model allowing terminal substitutions should be read as a sensitivity analysis. It does not estimate how often those substitutions would be tolerated.

The intended scope of sampling also matters. A survey that includes *Talonostrea* would interpret its compatibility with the S window differently from a survey restricted to the nominated core. The absence of *Talonostrea* matches with XSD under WC2 initially suggested an alternative for the narrower survey. The result changed substantially under GT2. Reporting these records separately makes that dependence apparent. Published primers developed for a broader set of bivalves face a different trade-off. The Gense et al. (2021) comparison matched all 43 core and all 45 other oyster mitogenomes under WC2. Broad recovery may be desirable in a multi-family survey.

<!-- page -->

### When a longer insert helps

COI LD contained more differences between *M. gigas* and *M. angulata* than either short window on complete references. The longer insert nevertheless shared identical sequences across these labels once partial records were admitted. A distance observed among a few complete genomes does not establish a universal diagnostic site. More bases also came at a cost in reference representation. Of the 2,044 regional COI records, 804 were unresolved for LD, compared with 163 for SD. Even where the long interval was available, many references required mismatches for a predicted product.

The complete COI identity across two nominal genera illustrates a second limitation. Changing the position of a COI primer cannot separate two records that carry the same complete coding sequence. Voucher review and independent evidence are needed to distinguish annotation errors, sample mix-ups and genuine shared ancestry. Population genomic evidence for gene flow between *M. gigas* and *M. angulata* further cautions against attributing each shared mitochondrial sequence to a single cause (Gagnaire et al. 2018). Both loci are mitochondrial. They cannot independently establish hybrid ancestry, and two environmental reads need not come from the same animal.

### Limitations and conclusions

These comparisons reuse sequences that informed primer selection. Some labels are represented by a single accession, and records of different lengths can come from the same animal. Our screening also omits binding-site indels and does not model amplification competition, inhibitors or variation in environmental DNA persistence. No independent specimen, mock-community or seawater data were used. We therefore propose 16S S and COI SD-Mix as candidates for a regional comparison, with 16S SD for broader geographic sampling. The most informative follow-up would test whether species with poor exact compatibility to COI SD gain consistent representation with the mixture, while retaining independently identified non-target oysters as controls.

## Data availability and declarations

**Data and code.** The reference panels, scripts and accession-level outputs are available at https://github.com/GUIBA-EX/MiOyster (analysis commit f0c10b8). Supplementary Tables S1–S7 and Figs. S1–S33 document the primer sets and matching results.

**Author contributions.** Fei Xia conceived the study, directed the analyses and prepared the manuscript. **Funding.** This research received no specific funding. **Competing interests.** The author declares no competing interests. **Ethics.** The study used public sequence records and involved no new sampling.

**AI assistance.** OpenAI Codex assisted with analysis scripts, data checks, figure preparation and manuscript drafting. The author is responsible for the interpretation and final text.

<!-- page -->

## References

Cock PJA, Antao T, Chang JT, Chapman BA, Cox CJ, Dalke A, Friedberg I, Hamelryck T, Kauff F, Wilczynski B, de Hoon MJL (2009) Biopython: freely available Python tools for computational molecular biology and bioinformatics. Bioinformatics 25:1422–1423. https://doi.org/10.1093/bioinformatics/btp163

Elbrecht V, Leese F (2015) Can DNA-based ecosystem assessments quantify species abundance? Testing primer bias and biomass–sequence relationships with an innovative metabarcoding protocol. PLOS ONE 10:e0130324. https://doi.org/10.1371/journal.pone.0130324

Ficetola GF, Coissac E, Zundel S, Riaz T, Shehzad W, Bessière J, Taberlet P, Pompanon F (2010) An In silico approach for the evaluation of DNA barcodes. BMC Genomics 11:434. https://doi.org/10.1186/1471-2164-11-434

Gagnaire PA, Lamy JB, Cornette F, Heurtebise S, Dégremont L, Flahauw E, Boudry P, Bierne N, Lapègue S (2018) Analysis of Genome-Wide Differentiation between Native and Introduced Populations of the Cupped Oysters Crassostrea gigas and Crassostrea angulata. Genome Biology and Evolution 10:2518–2534. https://doi.org/10.1093/gbe/evy194

Gense K, Peterseil V, Licina A, Wagner M, Cichna-Markl M, Dobrovolny S, Hochegger R (2021) Development of a DNA Metabarcoding Method for the Identification of Bivalve Species in Seafood Products. Foods 10:2618. https://doi.org/10.3390/foods10112618

Hsiao ST, Chuang SC, Chen KS, Ho PH, Wu CL, Chen CA (2016) DNA barcoding reveals that the common cupped oyster in Taiwan is the Portuguese oyster Crassostrea angulata (Ostreoida; Ostreidae), not C. gigas. Scientific Reports 6:34057. https://doi.org/10.1038/srep34057

Katoh K, Standley DM (2013) MAFFT multiple sequence alignment software version 7: improvements in performance and usability. Molecular Biology and Evolution 30:772–780. https://doi.org/10.1093/molbev/mst010

Meusnier I, Singer GAC, Landry JF, Hickey DA, Hebert PDN, Hajibabaei M (2008) A universal DNA mini-barcode for biodiversity analysis. BMC Genomics 9:214. https://doi.org/10.1186/1471-2164-9-214

Miya M, Sato Y, Fukunaga T, Sado T, Poulsen JY, Sato K, Minamoto T, Yamamoto S, Yamanaka H, Araki H, Kondoh M, Iwasaki W (2015) MiFish, a set of universal PCR primers for metabarcoding environmental DNA from fishes: detection of more than 230 subtropical marine species. Royal Society Open Science 2:150088. https://doi.org/10.1098/rsos.150088

Sekino M, Ishikawa H, Fujiwara A, Doyola-Solis EFC, Lebata-Ramos MJH, Yamashita H (2015) The first record of a cupped oyster species Crassostrea dianbaiensis in the waters of Japan. Fisheries Science 81:267–281. https://doi.org/10.1007/s12562-014-0838-3

Shi X, Jiang Y, Cao L, Zeng C (2024) Development of environmental DNA metabarcoding primers for marine mollusks and comparison with published primers. BMC Ecology and Evolution 24:73. https://doi.org/10.1186/s12862-024-02265-8

Untergasser A, Cutcutache I, Koressaar T, Ye J, Faircloth BC, Remm M, Rozen SG (2012) Primer3—new capabilities and interfaces. Nucleic Acids Research 40:e115. https://doi.org/10.1093/nar/gks596

Zhou Z, Qiu H, Chen Y, Qiu J, Zhang Y, Zhang J (2025) Species identity and spatial patterns of common oysters at oyster reefs of Guangdong, China. Frontiers in Marine Science 12:1602823. https://doi.org/10.3389/fmars.2025.1602823
