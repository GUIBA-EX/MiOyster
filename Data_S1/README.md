# Data S1. MiOyster v2.2.2

## Primer files

| Purpose | Downloads |
|---|---|
| Eight oligonucleotides with short IDs, e.g. `16S-SD_F` | [FASTA](sequences/all_testing_primers.fasta) · [CSV](sequences/all_testing_primers.csv) |
| The same sequences with the `MiOyster-` prefix | [FASTA](sequences/MiOyster_S-L.fasta) · [CSV](sequences/MiOyster_S-L.csv) |
| Pair definitions and lengths | [Pairs and spans](sequences/MiOyster_pairs_with_spans.csv) · [Coordinates](sequences/primer_pairs.csv) · [Oligonucleotide properties](sequences/oligos.csv) |
| Names used in earlier analyses | [Identifier history](sequences/identifier_history.tsv) · [Search codes and comparators](sequences/name_crosswalk.tsv) |

Version 2.2 adds the [external comparison](S24_benchmark.tsv). The four pairs and S1–S22 are unchanged from [v2.1](https://github.com/GUIBA-EX/MiOyster/tree/v2.1/Data_S1). Cite the version when reusing IDs. The [v1 catalogue](https://github.com/GUIBA-EX/MiOyster/tree/v1/sequences) used some of the same IDs for different sequences. The `v1` prefix identifies those records here. Rows marked `screen` or `alt` are comparison candidates.

## Files

| File numbers | Contents |
|---|---|
| [S1](S1_assays.tsv) · [S2](S2_labels.tsv) · [S3](S3_target_records.tsv) · [S4](S4_background.tsv) · [S5](S5_thermodynamics.tsv) | Pair statistics, results by reference label, target states, non-target matches and variant temperatures |
| [S6](S6_combinations.tsv) · [S7](S7_combination_changes.tsv) · [S8](S8_combination_labels.tsv) · [S9](S9_recovery.tsv) | Unions of the two COI matches, record-level gains and losses, changes by label and recovery by the other pair |
| [S10](S10_identity.tsv) · [S11](S11_COI_sensitivity.tsv) | Contiguous COI identity windows and record-level background checks under different scoring rules |
| [S12](S12_products.tsv) · [S13](S13_binding_sites.tsv) · [S14](S14_inserts.tsv) | Products under the primary rule, binding-site examples and target insert sequences for the four selected pairs |
| S15 [16S](S15_16S_core.tsv) · [COI](S15_COI_core.tsv) | Original MiOyster panel results, including the 43 complete mitogenomes in the core columns |
| [S16](S16_COI_search.tsv) · [S17](S17_COI_unions.tsv) | All 114 COI pair summaries and 3,185 short–long unions |
| [S18](S18_shared_panel.tsv) | Both inserts for the 1,538 target records matched by both selected COI pairs |
| [S19](S19_windows.tsv) | Reference projections for Figs. 1 and 2. The displayed flag selects the plotted rows. First coordinates are 17,520 and 150, respectively. |
| [S20](S20_identity_panel.tsv) | Representative inserts for the six panels of Fig. 4. Both 16S pairs share the 16S-SD rows because their matched inserts agree record by record. The frequency column counts occurrences within a label. |
| [S21](S21_mitogenomes.tsv) | Matched states and inserts from the same 43 complete target mitogenomes for all four pairs. Labels follow the original MiOyster panel. |
| [S22](S22_16S_comparison.tsv) | Both 16S matching states for 309 MIDORI2 target records. The 273 matched records each have one shared insert. NA marks an unmatched or unevaluable record. |
| [S23](S23_benchmark_primers.tsv) | Sequences in primer orientation, source, reference or reported length and comparison group. |
| [S24](S24_benchmark.tsv) | Per-pair counts for five scoring rules, non-target partitions, complete genomes and insert diversity. |
| [S25](S25_targets.tsv) | All target records by pair, including unmatched fragments. NA denotes no WC2 insert. |
| [S26](S26_complete.tsv) | Record-level results on the same 43 complete genomes for each pair. |
| [S27](S27_matches.tsv.gz) | Compressed table of 472,081 record–pair combinations matched under at least one of five rules, including separately classified groups. |
| [S28](S28_benchmark_labels.tsv) | Target counts and matches by original species label, including Fig. S2 data. |
| [S29](S29_benchmark_families.tsv) | WC2 counts by assay, group and family. |
| [S30](S30_oyster_windows.tsv) | Per-record mappings and shared panels for the eight oyster barcode pairs. The common flag requires all four windows of the marker to map. |

The S numbers here index data files. The nine numbered tables in Supporting Information S1 form a separate series. S1 and S2 supply Figs. 3 and S1, respectively. In S13 each target example is the most frequent pair of binding-site sequences for that label, with ties resolved by sequence order. All non-target products under the primary rule are retained.

The [compressed reference panel](reference_panel.tsv.gz) contains the 43 complete mitogenomes listed in S21, in their [original order](https://github.com/GUIBA-EX/MiOyster/blob/v1/data/panel.tsv). The [reproduction guide](../publications/submission/README.md) describes the scanner, external reference libraries and figure sources.

## Interpretation

Each MIDORI2 identifier includes a sequence interval. Use midori_id to join records within a marker. In S12 accession is the numerical row index in the original marker library. Coordinates in the product file are local to the database record. Template sequences are in primer orientation. In S3 the mutually exclusive states exact, WC1 and WC2 denote the least permissive rule admitting the sequence. Aggregate WC1 and WC2 counts are cumulative. A miss is an evaluable failure. Unknown means no qualifying product and insufficient information to evaluate the window.

The target epithets for the two genera Crassostrea and Magallana were angulata, ariakensis, belcheri, bilineata, brasiliana, corteziensis, dianbaiensis, gigas, gryphoides, hongkongensis, iredalei, madrasensis, mangle, nippona, rhizophorae, saidii, sikamea, tulipa and virginica. Some epithets are absent in one or both libraries. WP, AT and extension preserve historical study strata. These are label groups, not collection localities.

WC2 allows up to two substitutions per primer and requires the last three bases to match. GT2 additionally accepts G–T pairing. WC2_free removes only the terminal constraint. Non-target counts include Talonostrea, other Ostreidae outside the focal genera and records assigned to other named families. Other or unresolved labels of the two focal genera are counted separately. Record matches do not establish amplification in samples.

## External comparison

**Fig. 5** uses S24, S26 and S30. Core denotes the same 43 target mitogenomes. The shared panels contain 248 16S records and 57 COI records and require a mapped interval for every oyster barcode pair of that marker. The four broad mollusc pairs are outside that comparison. **Fig. S2** uses all target records, including fragments, so a zero can reflect missing sequence. The non-target totals use the full library per marker under the MiOyster target definition. They include species that other assays were designed to recover. Data are computational matches, not read proportions or laboratory sensitivity.

| Source | Assays | Interpretation |
|---|---|---|
| [Gense et al. 2021, Table 2](https://doi.org/10.3390/foods10112618) | Gense-Oys | Oyster row of a seafood assay, without adapters. The paper reports approximately 150 bp. The NC_001276.1 product is 146 bp. |
| [McDougall and Walker 2021, Table 5](https://noosabiosphere.org.au/wp-content/uploads/2021/12/FINAL-REPORT-Griffith-Oyster-NBRF-Project-Final-Report.pdf#page=20) | Ostreid_16S, COI_oys, COI_sacc | Public Noosa project report. The two annealing conditions for COI_sacc correspond to a single sequence pair. |
| [Shi et al. 2024, Table 1](https://doi.org/10.1186/s12862-024-02265-8) | Moll16S, MollCOI154, MollCOI253, MollCOI255 | Broad marine mollusc pairs from the two markers. The 12S assays were outside this comparison. |
| [Wang and Guo 2008, Table 2](https://www.researchgate.net/publication/259643859_Identification_of_Crassostrea_ariakensis_and_related_oysters_by_multiplex_species-specific_PCR) | Five inner COI reverse primers | Separate diagnostic analysis with [Folmer LCO1490](https://www.mbari.org/wp-content/uploads/2016/01/Folmer_94MMBB.pdf) assumed as the shared forward primer. The original table omits its sequence. |

The diagnostic screen preserved deliberate primer mismatches and used 70–600 bp to include a 546-bp product. Its zero WC2 counts cannot evaluate the original multiplex identification method. The bg fields use the same non-target partition across all assays. The exact, wc1 and wc2 fields are cumulative. The two sensitivity rules are separate. The unique_inserts and shared_inserts fields use all matched target records per pair, unlike the common COI subset of Table 3. The S23 external sequences are for comparison only and are excluded from all primary primer downloads.
