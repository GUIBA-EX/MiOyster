# MiOyster · 16S and COI primers for cupped oyster eDNA

**Fei Xia** · [简体中文](README.zh-CN.md) · [Offline report](report.html) · [All primers (FASTA)](sequences/all_testing_primers.fasta) · [Primer table (CSV)](sequences/all_testing_primers.csv) · [Project files](PROJECT_FILES.md)

[English preprint](publications/README.md) · [Article PDF](publications/MiOyster_preprint.pdf) · [Editable Word](publications/MiOyster_preprint.docx) · [Supplement](publications/Supplementary.pdf) · [Matching atlas](publications/Matching_atlas.pdf) · [Browse individual pairs](publications/matching/README.md)

**[Primer matching plates](#primer-matching-plates)** · [16S-S](#mioyster-16s-s) · [16S-SD](#mioyster-16s-sd) · [16S-XS](#mioyster-16s-xs) · [16S-XSD](#mioyster-16s-xsd) · [COI-SD](#mioyster-coi-sd) · [COI-LD](#mioyster-coi-ld) · [COI-SD-Mix](#mioyster-coi-sd-mix)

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


## Primer matching plates

Each row shows a representative reference where available. Both sites are oriented 5′ to 3′ as the primers are written. Orange marks mismatches and red marks mismatches within the boxed terminal three bases. NA indicates an incomplete or unavailable alignment. Select a plate to open the full-size PNG.

[16S-S](#mioyster-16s-s) · [16S-SD](#mioyster-16s-sd) · [16S-XS](#mioyster-16s-xs) · [16S-XSD](#mioyster-16s-xsd) · [COI-SD](#mioyster-coi-sd) · [COI-LD](#mioyster-coi-ld) · [COI-SD-Mix](#mioyster-coi-sd-mix)

### MiOyster-16S-S

[![MiOyster-16S-S](publications/matching/01_MiOyster-16S-S.png)](publications/matching/01_MiOyster-16S-S.png)

### MiOyster-16S-SD

[![MiOyster-16S-SD](publications/matching/02_MiOyster-16S-SD.png)](publications/matching/02_MiOyster-16S-SD.png)

### MiOyster-16S-XS

[![MiOyster-16S-XS](publications/matching/03_MiOyster-16S-XS.png)](publications/matching/03_MiOyster-16S-XS.png)

### MiOyster-16S-XSD

[![MiOyster-16S-XSD](publications/matching/04_MiOyster-16S-XSD.png)](publications/matching/04_MiOyster-16S-XSD.png)

### MiOyster-COI-SD

[![MiOyster-COI-SD](publications/matching/05_MiOyster-COI-SD.png)](publications/matching/05_MiOyster-COI-SD.png)

### MiOyster-COI-LD

[![MiOyster-COI-LD](publications/matching/06_MiOyster-COI-LD.png)](publications/matching/06_MiOyster-COI-LD.png)

### MiOyster-COI-SD-Mix

Each column represents one of the 25 component pairs. The final column shows the best match for each reference. Expand a forward primer below the matrix to see its five alignments.

[![MiOyster-COI-SD-Mix](publications/matching/07_MiOyster-COI-SD-Mix.png)](publications/matching/07_MiOyster-COI-SD-Mix.png)

<details>
<summary><strong>F1 × R1–R5</strong> · 5 alignments</summary>

**F1 × R1**

[![MiOyster-COI-SD-Mix F1 × R1](publications/matching/08_mix11.png)](publications/matching/08_mix11.png)

**F1 × R2**

[![MiOyster-COI-SD-Mix F1 × R2](publications/matching/09_mix12.png)](publications/matching/09_mix12.png)

**F1 × R3**

[![MiOyster-COI-SD-Mix F1 × R3](publications/matching/10_mix13.png)](publications/matching/10_mix13.png)

**F1 × R4**

[![MiOyster-COI-SD-Mix F1 × R4](publications/matching/11_mix14.png)](publications/matching/11_mix14.png)

**F1 × R5**

[![MiOyster-COI-SD-Mix F1 × R5](publications/matching/12_mix15.png)](publications/matching/12_mix15.png)

</details>

<details>
<summary><strong>F2 × R1–R5</strong> · 5 alignments</summary>

**F2 × R1**

[![MiOyster-COI-SD-Mix F2 × R1](publications/matching/13_mix21.png)](publications/matching/13_mix21.png)

**F2 × R2**

[![MiOyster-COI-SD-Mix F2 × R2](publications/matching/14_mix22.png)](publications/matching/14_mix22.png)

**F2 × R3**

[![MiOyster-COI-SD-Mix F2 × R3](publications/matching/15_mix23.png)](publications/matching/15_mix23.png)

**F2 × R4**

[![MiOyster-COI-SD-Mix F2 × R4](publications/matching/16_mix24.png)](publications/matching/16_mix24.png)

**F2 × R5**

[![MiOyster-COI-SD-Mix F2 × R5](publications/matching/17_mix25.png)](publications/matching/17_mix25.png)

</details>

<details>
<summary><strong>F3 × R1–R5</strong> · 5 alignments</summary>

**F3 × R1**

[![MiOyster-COI-SD-Mix F3 × R1](publications/matching/18_mix31.png)](publications/matching/18_mix31.png)

**F3 × R2**

[![MiOyster-COI-SD-Mix F3 × R2](publications/matching/19_mix32.png)](publications/matching/19_mix32.png)

**F3 × R3**

[![MiOyster-COI-SD-Mix F3 × R3](publications/matching/20_mix33.png)](publications/matching/20_mix33.png)

**F3 × R4**

[![MiOyster-COI-SD-Mix F3 × R4](publications/matching/21_mix34.png)](publications/matching/21_mix34.png)

**F3 × R5**

[![MiOyster-COI-SD-Mix F3 × R5](publications/matching/22_mix35.png)](publications/matching/22_mix35.png)

</details>

<details>
<summary><strong>F4 × R1–R5</strong> · 5 alignments</summary>

**F4 × R1**

[![MiOyster-COI-SD-Mix F4 × R1](publications/matching/23_mix41.png)](publications/matching/23_mix41.png)

**F4 × R2**

[![MiOyster-COI-SD-Mix F4 × R2](publications/matching/24_mix42.png)](publications/matching/24_mix42.png)

**F4 × R3**

[![MiOyster-COI-SD-Mix F4 × R3](publications/matching/25_mix43.png)](publications/matching/25_mix43.png)

**F4 × R4**

[![MiOyster-COI-SD-Mix F4 × R4](publications/matching/26_mix44.png)](publications/matching/26_mix44.png)

**F4 × R5**

[![MiOyster-COI-SD-Mix F4 × R5](publications/matching/27_mix45.png)](publications/matching/27_mix45.png)

</details>

<details>
<summary><strong>F5 × R1–R5</strong> · 5 alignments</summary>

**F5 × R1**

[![MiOyster-COI-SD-Mix F5 × R1](publications/matching/28_mix51.png)](publications/matching/28_mix51.png)

**F5 × R2**

[![MiOyster-COI-SD-Mix F5 × R2](publications/matching/29_mix52.png)](publications/matching/29_mix52.png)

**F5 × R3**

[![MiOyster-COI-SD-Mix F5 × R3](publications/matching/30_mix53.png)](publications/matching/30_mix53.png)

**F5 × R4**

[![MiOyster-COI-SD-Mix F5 × R4](publications/matching/31_mix54.png)](publications/matching/31_mix54.png)

**F5 × R5**

[![MiOyster-COI-SD-Mix F5 × R5](publications/matching/32_mix55.png)](publications/matching/32_mix55.png)

</details>
