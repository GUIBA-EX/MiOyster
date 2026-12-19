# MiOyster · 16S and COI primers for cupped oyster eDNA

**Fei Xia** · [简体中文](README.zh-CN.md) · [Offline report](report.html) · [All primers (FASTA)](sequences/all_testing_primers.fasta) · [Primer table (CSV)](sequences/all_testing_primers.csv) · [Project files](PROJECT_FILES.md)

[English preprint](publications/README.md) · [Article PDF](publications/MiOyster_preprint.pdf) · [Editable Word](publications/MiOyster_preprint.docx) · [Supplement](publications/Supplementary.pdf) · [Matching atlas](publications/Matching_atlas.pdf) · [Browse individual pairs](publications/matching/README.md)

MiOyster contains six primer pairs and one primer mix for environmental DNA metabarcoding of *Crassostrea* sensu lato, including *Magallana*. The project evaluates mitochondrial 16S and COI on a common panel of complete mitogenomes and separate collections of partial sequences. **All seven designs are computational candidates. Laboratory and field performance remain untested.**

![Product sizes and paired matches on complete mitochondrial references](figures/MiOyster_overview.svg)

## Selecting a design for evaluation

- **Indo-Pacific sampling.** 16S-S and COI-SD-Mix each matched all 41 complete regional references exactly. Including fragments and additional assemblies, the counts were 211/212 and 1,776/1,882 evaluable sequences. COI-SD is the single-pair option for the same 119 bp insert as SD-Mix.
- **Atlantic coverage.** 16S-SD matched all 43 complete core records exactly. COI-LD matched 20/43 exactly and 43/43 under WC2. Neither Atlantic core species had an exact COI-LD match.
- **Closely related labels.** The 253 bp COI-LD insert differed by 6–9 bases between *M. gigas* and *M. angulata* in the paired complete records. Two inserts carried both labels after fragments were included. Retain ambiguous assignments. Both markers are mitochondrial.

[16S designs and evidence](16S.md) · [COI designs and evidence](markers/COI/README.md) · [Coverage by design](results/marker_comparison.csv) · [Paired distances](markers/COI/results/distances.tsv)

## Primer catalogue

The [seven designs](sequences/primer_sets.csv) have 22 primer IDs and [20 distinct oligo sequences](sequences/unique_oligos.csv). Names denote marker, relative product size (XS, S or L), degeneracy (D) and direction (_F or _R). All sequences are written 5′ to 3′ without adapters. [Name crosswalk](sequences/id_map.csv)

| Marker | Design | Product / insert (bp) | Oligos |
|---|---|---:|---|
|16S|XS, XSD|139 / 95|[Shorter window](sequences/primer_pairs.csv)|
|16S|S, SD|162 / 122|[Regional and broader coverage](sequences/primers.fasta)|
|COI|SD|163 / 119|[Single-pair designs](markers/COI/sequences/primer_pairs.csv)|
|COI|SD-Mix|160–169 / 119|[Five forward and five reverse components](markers/COI/sequences/pool.tsv)|
|COI|LD|295 / 253|[Longer window](markers/COI/sequences/primers.fasta)|

The [27 distinct Mix variants](sequences/COI_SD-Mix_variants.csv) expand the ten components already listed in the catalogue. R1 and R2 share one variant. The model combines possible hits across 25 component pairings and does not estimate competition or abundance.

## Interpreting the results

The common panel includes 41 Indo-Pacific records, two Atlantic records, 45 other oysters, one *Talonostrea* and one DB1. The latter two groups are reported separately. WC2 permits up to two substitutions per primer with compatible terminal three bases. Partial records with insufficient sequence and no match are unresolved. The two markers have different fragment denominators. Reference counts are neither independent field detections nor a measure of taxonomic specificity.

## Offline use and reproduction

Download [report.html](report.html) and open it locally to switch between markers, export sequences and query trimmed ASVs. For batch lookup, run the following examples from the repository root with Biopython installed. Substitute your primer-trimmed FASTA for the final argument.

```sh
python3 scripts/lookup.py MiOyster-16S-S sequences/MiOyster-16S-S_inserts.fasta
python3 scripts/lookup.py MiOyster-COI-SD-Mix markers/COI/sequences/MiOyster-COI-SD-Mix_inserts.fasta
```

Run `python3 scripts/verify.py` for an offline consistency check. With Python 3.10–3.12, a C++17 compiler, gzip and the [Python dependencies](requirements.txt), run `sh scripts/rebuild.sh` to regenerate both markers and the shared catalogue from frozen inputs. This overwrites derived files. See the [reproduction guide](PROJECT_FILES.md), [16S methods](docs/METHODS.md) and [COI methods](markers/COI/docs/METHODS.md).
