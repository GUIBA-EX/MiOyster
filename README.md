# MiOyster · 16S and COI primers for cupped oyster eDNA

**Fei Xia** · [简体中文](README.zh-CN.md) · [Primer FASTA](sequences/all_testing_primers.fasta) · [Primer CSV](sequences/all_testing_primers.csv) · [Preprint](publications/MiOyster_preprint.pdf) · [Matching plates](#primer-matching-plates) · [Offline tools](#offline-use-and-reproduction)

MiOyster compares six primer pairs and one mixture for environmental DNA metabarcoding of *Crassostrea* sensu lato, including *Magallana*. **All seven designs are computational candidates. Laboratory and field performance remain untested.**

## Selecting a design for evaluation

Select a design to see its matching plate. Insert lengths exclude both primers. The core panel contains the 41 Indo-Pacific mitogenomes plus two Atlantic mitogenomes. **WC2** includes exact matches and allows up to two substitutions per primer, with all three bases at each 3′ end compatible.

| Design & plate | Product / insert (bp) | Indo-Pacific exact | Core exact | Core WC2 |
|:---|---:|---:|---:|---:|
| [16S-S](#mioyster-16s-s) | 162 / 122 | 41/41 | 42/43 | 43/43 |
| [16S-SD](#mioyster-16s-sd) | 162 / 122 | 41/41 | 43/43 | 43/43 |
| [16S-XS](#mioyster-16s-xs) | 139 / 95 | 37/41 | 37/43 | 41/43 |
| [16S-XSD](#mioyster-16s-xsd) | 139 / 95 | 41/41 | 41/43 | 41/43 |
| [COI-SD](#mioyster-coi-sd) | 163 / 119 | 35/41 | 35/43 | 41/43 |
| [COI-LD](#mioyster-coi-ld) | 295 / 253 | 20/41 | 20/43 | 43/43 |
| [COI-SD-Mix](#mioyster-coi-sd-mix) | 160–169 / 119 | 41/41 | 41/43 | 41/43 |

- **Indo-Pacific coverage.** With fragments and additional assemblies included, 16S-S matched 211/212 evaluable records exactly. COI-SD-Mix matched 1,776/1,882. The single COI-SD pair targets the same 119 bp insert as the mixture.
- **Atlantic coverage.** Only 16S-SD matched all 43 core references exactly. COI-LD matched both Atlantic references under WC2, but neither exactly.
- **Closely related species.** The COI-LD inserts of *M. gigas* and *M. angulata* differed by [6–9 bases](markers/COI/results/distances.tsv) on complete genomes. Adding fragments revealed two insert sequences carrying both labels. Retain both candidates for ambiguous sequences.

<details>
<summary>Coverage plot, non-target matches and interpretation</summary>

![Product lengths and matches on complete mitogenomes](figures/MiOyster_overview.svg)

The final column of the plot counts WC2 matches among 45 other oyster mitogenomes. One *Talonostrea* and one DB1 record are reported separately. Both markers are mitochondrial. Each has a different fragment collection. Fragments with insufficient site coverage and no match remain unresolved. Reference matches alone cannot establish field detection rates or specificity.

[16S evidence](16S.md) · [COI evidence](markers/COI/README.md) · [Comparison data](results/marker_comparison.csv)

</details>

## Primer catalogue

The [seven designs](sequences/primer_sets.csv) use 22 primer IDs and [20 distinct sequences](sequences/unique_oligos.csv). Sequences run 5′ to 3′ without adapters. XS, S and L indicate relative product length, D indicates degeneracy, and `_F` and `_R` indicate direction.

| Marker | Pairs and components | Sequences |
|---|---|---|
| 16S | [Four pairs](sequences/primer_pairs.csv) | [FASTA](sequences/primers.fasta) |
| COI | [Two pairs](markers/COI/sequences/primer_pairs.csv) | [FASTA](markers/COI/sequences/primers.fasta) |
| COI SD-Mix | [Five forward and five reverse components](markers/COI/sequences/pool.tsv) | [27 distinct variants](sequences/COI_SD-Mix_variants.csv) |

The 27 variants expand the ten mixture components. R1 and R2 share one variant. A record counts once if any of the 25 pairings matches. This calculation does not predict competition or abundance. [Previous and current names](sequences/id_map.csv)

## Preprint and supporting files

*MiOyster: in silico evaluation of 16S and COI primers for cupped oyster eDNA metabarcoding* · Fei Xia · Preprint, not peer reviewed

- **Article** · [PDF](publications/MiOyster_preprint.pdf) · [Word](publications/MiOyster_preprint.docx)
- **Supplementary information** · [PDF](publications/Supplementary.pdf) · [Word](publications/Supplementary.docx) · [Figures, tables and source files](publications/README.md)

## Offline use and reproduction

Download [report.html](report.html) and open it locally to switch markers, export sequences and look up primer-trimmed ASVs. See [Project files](PROJECT_FILES.md) for the data layout and reproduction guide.

<details>
<summary>Batch lookup, verification and rebuilding</summary>

With Biopython installed, run these examples from the repository root. Replace the last argument with your own primer-trimmed FASTA.

```sh
python3 scripts/lookup.py MiOyster-16S-S sequences/MiOyster-16S-S_inserts.fasta
python3 scripts/lookup.py MiOyster-COI-SD-Mix markers/COI/sequences/MiOyster-COI-SD-Mix_inserts.fasta
```

Run `python3 scripts/verify.py` to check local files. Rebuilding requires Python 3.10–3.12, a C++17 compiler, gzip and the [Python dependencies](requirements.txt). The command `sh scripts/rebuild.sh` regenerates both marker analyses and the shared catalogue from frozen inputs. **It overwrites derived files.**

[16S methods](docs/METHODS.md) · [COI methods](markers/COI/docs/METHODS.md)

</details>

## Primer matching plates

[All 32 plates in one PDF](publications/Matching_atlas.pdf) · [Individual PDFs and PNGs](publications/matching/README.md) · [Compare designs](#selecting-a-design-for-evaluation)

Each alignment shows representative references. Both primer sites read 5′ to 3′. Orange marks mismatches, and red marks mismatches within the boxed terminal three bases. **NA** means a complete alignment is unavailable. On these plates, **WC2** marks only non-exact matches that pass the rule. Exact matches have their own label. Select an image for the full-size PNG.

[16S](#mioyster-16s-s) · [COI](#mioyster-coi-sd) · [COI SD-Mix](#mioyster-coi-sd-mix)

### MiOyster-16S-S

[![MiOyster-16S-S](publications/matching/01_MiOyster-16S-S.png)](publications/matching/01_MiOyster-16S-S.png)

[PDF](publications/matching/01_MiOyster-16S-S.pdf) · [Back to comparison](#selecting-a-design-for-evaluation)

### MiOyster-16S-SD

[![MiOyster-16S-SD](publications/matching/02_MiOyster-16S-SD.png)](publications/matching/02_MiOyster-16S-SD.png)

[PDF](publications/matching/02_MiOyster-16S-SD.pdf) · [Back to comparison](#selecting-a-design-for-evaluation)

### MiOyster-16S-XS

[![MiOyster-16S-XS](publications/matching/03_MiOyster-16S-XS.png)](publications/matching/03_MiOyster-16S-XS.png)

[PDF](publications/matching/03_MiOyster-16S-XS.pdf) · [Back to comparison](#selecting-a-design-for-evaluation)

### MiOyster-16S-XSD

[![MiOyster-16S-XSD](publications/matching/04_MiOyster-16S-XSD.png)](publications/matching/04_MiOyster-16S-XSD.png)

[PDF](publications/matching/04_MiOyster-16S-XSD.pdf) · [Back to comparison](#selecting-a-design-for-evaluation)

### MiOyster-COI-SD

[![MiOyster-COI-SD](publications/matching/05_MiOyster-COI-SD.png)](publications/matching/05_MiOyster-COI-SD.png)

[PDF](publications/matching/05_MiOyster-COI-SD.pdf) · [Back to comparison](#selecting-a-design-for-evaluation)

### MiOyster-COI-LD

[![MiOyster-COI-LD](publications/matching/06_MiOyster-COI-LD.png)](publications/matching/06_MiOyster-COI-LD.png)

[PDF](publications/matching/06_MiOyster-COI-LD.pdf) · [Back to comparison](#selecting-a-design-for-evaluation)

### MiOyster-COI-SD-Mix

Each column represents one of the 25 component pairs. The final column shows the best match for each reference. Expand a forward primer below the matrix to see its five alignments.

[![MiOyster-COI-SD-Mix](publications/matching/07_MiOyster-COI-SD-Mix.png)](publications/matching/07_MiOyster-COI-SD-Mix.png)

[PDF](publications/matching/07_MiOyster-COI-SD-Mix.pdf) · [Back to comparison](#selecting-a-design-for-evaluation)

<details>
<summary><strong>F1 × R1–R5</strong> · 5 alignments</summary>

**F1 × R1** · [PDF](publications/matching/08_mix11.pdf)

[![MiOyster-COI-SD-Mix F1 × R1](publications/matching/08_mix11.png)](publications/matching/08_mix11.png)

**F1 × R2** · [PDF](publications/matching/09_mix12.pdf)

[![MiOyster-COI-SD-Mix F1 × R2](publications/matching/09_mix12.png)](publications/matching/09_mix12.png)

**F1 × R3** · [PDF](publications/matching/10_mix13.pdf)

[![MiOyster-COI-SD-Mix F1 × R3](publications/matching/10_mix13.png)](publications/matching/10_mix13.png)

**F1 × R4** · [PDF](publications/matching/11_mix14.pdf)

[![MiOyster-COI-SD-Mix F1 × R4](publications/matching/11_mix14.png)](publications/matching/11_mix14.png)

**F1 × R5** · [PDF](publications/matching/12_mix15.pdf)

[![MiOyster-COI-SD-Mix F1 × R5](publications/matching/12_mix15.png)](publications/matching/12_mix15.png)

</details>

<details>
<summary><strong>F2 × R1–R5</strong> · 5 alignments</summary>

**F2 × R1** · [PDF](publications/matching/13_mix21.pdf)

[![MiOyster-COI-SD-Mix F2 × R1](publications/matching/13_mix21.png)](publications/matching/13_mix21.png)

**F2 × R2** · [PDF](publications/matching/14_mix22.pdf)

[![MiOyster-COI-SD-Mix F2 × R2](publications/matching/14_mix22.png)](publications/matching/14_mix22.png)

**F2 × R3** · [PDF](publications/matching/15_mix23.pdf)

[![MiOyster-COI-SD-Mix F2 × R3](publications/matching/15_mix23.png)](publications/matching/15_mix23.png)

**F2 × R4** · [PDF](publications/matching/16_mix24.pdf)

[![MiOyster-COI-SD-Mix F2 × R4](publications/matching/16_mix24.png)](publications/matching/16_mix24.png)

**F2 × R5** · [PDF](publications/matching/17_mix25.pdf)

[![MiOyster-COI-SD-Mix F2 × R5](publications/matching/17_mix25.png)](publications/matching/17_mix25.png)

</details>

<details>
<summary><strong>F3 × R1–R5</strong> · 5 alignments</summary>

**F3 × R1** · [PDF](publications/matching/18_mix31.pdf)

[![MiOyster-COI-SD-Mix F3 × R1](publications/matching/18_mix31.png)](publications/matching/18_mix31.png)

**F3 × R2** · [PDF](publications/matching/19_mix32.pdf)

[![MiOyster-COI-SD-Mix F3 × R2](publications/matching/19_mix32.png)](publications/matching/19_mix32.png)

**F3 × R3** · [PDF](publications/matching/20_mix33.pdf)

[![MiOyster-COI-SD-Mix F3 × R3](publications/matching/20_mix33.png)](publications/matching/20_mix33.png)

**F3 × R4** · [PDF](publications/matching/21_mix34.pdf)

[![MiOyster-COI-SD-Mix F3 × R4](publications/matching/21_mix34.png)](publications/matching/21_mix34.png)

**F3 × R5** · [PDF](publications/matching/22_mix35.pdf)

[![MiOyster-COI-SD-Mix F3 × R5](publications/matching/22_mix35.png)](publications/matching/22_mix35.png)

</details>

<details>
<summary><strong>F4 × R1–R5</strong> · 5 alignments</summary>

**F4 × R1** · [PDF](publications/matching/23_mix41.pdf)

[![MiOyster-COI-SD-Mix F4 × R1](publications/matching/23_mix41.png)](publications/matching/23_mix41.png)

**F4 × R2** · [PDF](publications/matching/24_mix42.pdf)

[![MiOyster-COI-SD-Mix F4 × R2](publications/matching/24_mix42.png)](publications/matching/24_mix42.png)

**F4 × R3** · [PDF](publications/matching/25_mix43.pdf)

[![MiOyster-COI-SD-Mix F4 × R3](publications/matching/25_mix43.png)](publications/matching/25_mix43.png)

**F4 × R4** · [PDF](publications/matching/26_mix44.pdf)

[![MiOyster-COI-SD-Mix F4 × R4](publications/matching/26_mix44.png)](publications/matching/26_mix44.png)

**F4 × R5** · [PDF](publications/matching/27_mix45.pdf)

[![MiOyster-COI-SD-Mix F4 × R5](publications/matching/27_mix45.png)](publications/matching/27_mix45.png)

</details>

<details>
<summary><strong>F5 × R1–R5</strong> · 5 alignments</summary>

**F5 × R1** · [PDF](publications/matching/28_mix51.pdf)

[![MiOyster-COI-SD-Mix F5 × R1](publications/matching/28_mix51.png)](publications/matching/28_mix51.png)

**F5 × R2** · [PDF](publications/matching/29_mix52.pdf)

[![MiOyster-COI-SD-Mix F5 × R2](publications/matching/29_mix52.png)](publications/matching/29_mix52.png)

**F5 × R3** · [PDF](publications/matching/30_mix53.pdf)

[![MiOyster-COI-SD-Mix F5 × R3](publications/matching/30_mix53.png)](publications/matching/30_mix53.png)

**F5 × R4** · [PDF](publications/matching/31_mix54.pdf)

[![MiOyster-COI-SD-Mix F5 × R4](publications/matching/31_mix54.png)](publications/matching/31_mix54.png)

**F5 × R5** · [PDF](publications/matching/32_mix55.pdf)

[![MiOyster-COI-SD-Mix F5 × R5](publications/matching/32_mix55.png)](publications/matching/32_mix55.png)

</details>

[Back to comparison](#selecting-a-design-for-evaluation)
