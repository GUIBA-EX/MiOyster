# MiOyster publications

**Current preprint** · [Article and supporting information](submission/README.md) · [Data S1](../Data_S1/)

Version 2.2 adds the external primer comparison. [Version 2.1](https://github.com/GUIBA-EX/MiOyster/tree/v2.1) introduced 16S-S. [Version 2](https://github.com/GUIBA-EX/MiOyster/tree/v2) preserves the three-pair catalogue, preprint and supporting files.

## Archived v1 preprint

**MiOyster: in silico evaluation of 16S and COI primers for cupped oyster eDNA metabarcoding**

Fei Xia · The University of Tokyo · 19 December 2026 · Research preprint, not peer reviewed

| Document | Read | Edit | Source |
|---|---|---|---|
| Article with four figures and Table 1 | [PDF, 10 pages](MiOyster_preprint.pdf) | [Word](MiOyster_preprint.docx) | [Markdown](MiOyster_preprint.md) |
| Supplementary methods, Tables S1–S7 and Figs. S1–S33 | [PDF, 40 pages](Supplementary.pdf) | [Word](Supplementary.docx) | [Methods and tables](Supplementary.md) |
| Primer matching atlas, Figs. S2–S33 | [PDF, 32 plates](Matching_atlas.pdf) | [Individual PDFs and PNGs](matching/README.md) | [Binding sites and differences](figure_data.json) |

The seven candidates were evaluated on public sequence records. A match indicates sequence compatibility under the stated rules. No laboratory or field validation was performed.

On the same 1,881 evaluable Indo-Pacific records, 301 matched only the short COI mixture exactly and 25 matched only the single pair exactly. When up to two substitutions per primer were allowed with the terminal three positions conserved, the two totals differed by just one record. The two designs retain the same 119-bp insert.

## Figures

| Figure | Subject | Vector | Preview |
|---|---|---|---|
| 1 | Reference windows and primer orientation | [PDF](figures/Fig1_windows.pdf) | [PNG](figures/Fig1_windows.png) |
| 2 | Exact matches and evaluable records by label | [PDF](figures/Fig2_exact.pdf) | [PNG](figures/Fig2_exact.png) |
| 3 | Species weighting and background matches | [PDF](figures/Fig3_tradeoffs.pdf) | [PNG](figures/Fig3_tradeoffs.png) |
| 4 | Insert differences and shared labels | [PDF](figures/Fig4_identity.pdf) | [PNG](figures/Fig4_identity.png) |
| S1 | WC2 matches by label | [PDF](figures/FigS1_WC2.pdf) | [PNG](figures/FigS1_WC2.png) |
| S2–S33 | Individual pairs and mixture | [Atlas](Matching_atlas.pdf) | [Plate index](matching/README.md) |

![Exact paired matches among evaluable references](figures/Fig2_exact.png)

## Tables and underlying data

The TSV files reproduce the displayed values and precision. Table S5 expands the two group headings to keep column names unique. Definitions and sampling limits are given in the [supplement](Supplementary.md).

| Table | Download | Related records |
|---|---|---|
| 1 | [Complete mitogenomes](tables/Table1.tsv) | [Cross-marker comparison](../results/marker_comparison.csv) |
| S1 | [Primer catalogue](tables/TableS1.tsv) | [Pair identifiers](../sequences/primer_sets.csv) · [All 22 primer IDs](../sequences/all_testing_primers.csv) |
| S2 | [Expanded mixture sequences](tables/TableS2.tsv) | [27 distinct variants](../sequences/COI_SD-Mix_variants.csv) |
| S3 | [Thermodynamic screen](tables/TableS3.tsv) | [16S](../results/thermodynamics.tsv) · [COI](../markers/COI/results/thermodynamics.tsv) |
| S4 | [Indo-Pacific coverage](tables/TableS4.tsv) | [16S](../results/species.tsv) · [COI](../markers/COI/results/species.tsv) |
| S5 | [Background fragments](tables/TableS5.tsv) | [16S](../results/comparison.tsv) · [COI](../markers/COI/results/comparison.tsv) |
| S6 | [All 25 mixture pairings](tables/TableS6.tsv) | [Component sequences and coordinates](../markers/COI/sequences/pool_pairs.tsv) |
| S7 | [Comparators](tables/TableS7.tsv) | [16S products](../results/products.tsv) · [COI products, gzipped](../markers/COI/results/products.tsv.gz) |

## Rebuild the publication

The analysis snapshot is [f0c10b8](https://github.com/GUIBA-EX/MiOyster/commit/f0c10b8cb9f01b9a66326399dbf5714424069fc4). Use a checkout that includes this publication directory. The scripts read the frozen local outputs described in [Project files](../PROJECT_FILES.md). No sequence downloads are needed. Use a recent Python environment with the [rendering dependencies](source/requirements.txt) installed. Run these commands from the repository root.

```sh
python3 publications/source/evidence.py
python3 publications/source/illustrate.py
python3 publications/source/preview.py
python3 publications/source/tables.py
python3 publications/source/typeset.py
```

The first script checks plotted positive templates and classifications against the paired scans. It lists unavailable intervals and writes the figure data. The next two scripts create the vector figures, atlas and raster previews. The table script updates Table 1 in the article, rewrites the supplement from its template and exports the TSV files. The last script builds both PDF and Word documents. Word pagination can depend on installed fonts. The vector PDFs preserve the intended layout.
