# Data S1. MiOyster v2.1

The primary files are [primer pairs](sequences/primer_pairs.csv), [oligonucleotides](sequences/oligos.csv), [FASTA](sequences/primers.fasta) and the [identifier crosswalk](sequences/name_crosswalk.tsv). The [FASTA](sequences/all_testing_primers.fasta) and [CSV](sequences/all_testing_primers.csv) use short IDs such as `16S-SD_F`. The [project FASTA](sequences/MiOyster_S-L.fasta) and [project CSV](sequences/MiOyster_S-L.csv) add `MiOyster-` to each ID. Both sets contain the same eight sequences. See [pairs and spans](sequences/MiOyster_pairs_with_spans.csv) and [previous names](sequences/identifier_history.tsv). Record the version or commit when reusing these IDs. The original repository did not include v1 in its identifiers. In these tables the v1 prefix distinguishes those sequences from the revised pairs. SD-screen and LD-screen are intermediate candidates, distinct from v1. The alternative pairs are comparison designs.

**Version 2.1** adds [16S-S](sequences/16S-S.fasta), previously 16S-A5. The other three pairs retain their [v2 sequences](https://github.com/GUIBA-EX/MiOyster/tree/v2/Data_S1/sequences). The [v1 16S-S](https://github.com/GUIBA-EX/MiOyster/tree/v1/sequences) has different sequences.

## Files

| File numbers | Contents |
|---|---|
| S1–S5 | Pair statistics, results by reference label, target states, non-target matches and variant temperatures |
| S6–S9 | Unions of the two COI matches, record-level gains and losses, changes by label and recovery by the other pair |
| S10–S11 | Contiguous COI identity windows and record-level background checks under different scoring rules |
| S12–S14 | Products under the primary rule, binding-site examples and target insert sequences for the four selected pairs |
| S15 | Original MiOyster panel results, including the 43 complete mitogenomes in the core columns |
| S16–S17 | All 114 COI pair summaries and 3,185 short–long unions |
| S18 | Both inserts for the 1,538 target records matched by both selected COI pairs |
| S19 | Reference projections for Figs. 1 and 2. The displayed flag selects the plotted rows. First coordinates are 17,520 and 150, respectively. |
| S20 | Representative inserts for the six panels of Fig. 4. Both 16S pairs share the 16S-SD rows because their matched inserts agree record by record. The frequency column counts occurrences within a label. |
| S21 | Matched states and inserts from the same 43 complete target mitogenomes for all four pairs. Labels follow the original MiOyster panel. |
| [S22](S22_16S_comparison.tsv) | Both 16S matching states for 309 MIDORI2 target records. The 273 matched records each have one shared insert. NA marks an unmatched or unevaluable record. |

The S numbers here index data files. The six numbered tables in Supporting Information S1 form a separate series. S1 and S2 supply Figs. 3 and S1, respectively. In S13 each target example is the most frequent pair of binding-site sequences for that label, with ties resolved by sequence order. All non-target products under the primary rule are retained.

## Interpretation

Each MIDORI2 identifier includes a sequence interval. Use midori_id to join records within a marker. In S12 accession is the numerical row index in the original marker library. Coordinates in the product file are local to the database record. Template sequences are in primer orientation. In S3 the mutually exclusive states exact, WC1 and WC2 denote the least permissive rule admitting the sequence. Aggregate WC1 and WC2 counts are cumulative. A miss is an evaluable failure. Unknown means no qualifying product and insufficient information to evaluate the window.

The target epithets for the two genera Crassostrea and Magallana were angulata, ariakensis, belcheri, bilineata, brasiliana, corteziensis, dianbaiensis, gigas, gryphoides, hongkongensis, iredalei, madrasensis, mangle, nippona, rhizophorae, saidii, sikamea, tulipa and virginica. Some epithets are absent in one or both libraries. WP, AT and extension preserve historical study strata. These are label groups, not collection localities.

WC2 allows up to two substitutions per primer and requires the last three bases to match. GT2 additionally accepts G–T pairing. WC2_free removes only the terminal constraint. Non-target counts include Talonostrea, other Ostreidae outside the focal genera and records assigned to other named families. Other or unresolved labels of the two focal genera are counted separately. Record matches do not establish amplification in samples.
