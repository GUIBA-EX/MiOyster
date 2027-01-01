# MiOyster, a set of PCR primers for metabarcoding environmental DNA from cupped oysters: in silico matches to over 99% of evaluable target records

**Fei Xia**, The University of Tokyo, Japan

**Version 2.2.2** compares four MiOyster pairs with eight external barcode pairs. The five species-specific diagnostic comparisons are reported separately. [Previous preprint](https://github.com/GUIBA-EX/MiOyster/tree/v2.1/publications/submission) · [Primer sources](../../Data_S1/S23_benchmark_primers.tsv) · [Comparison data](../../Data_S1/S24_benchmark.tsv)

[Manuscript PDF](MiOyster_v2.pdf) · [Word](MiOyster_v2.docx) · [Source](MiOyster_v2.md) · [Supporting Information S1](Supplementary.pdf) · [Supporting Information Word](Supplementary.docx) · [Data S1](../../Data_S1/README.md)

| Earlier code | Final pair | Product | Insert | Degeneracy F/R |
|---|---|---:|---:|---:|
| 16S-A5 | 16S-S | 148 bp | 105 bp | 1/1 |
| 16S-A6 | 16S-SD | 143 bp | 105 bp | 1/8 |
| S303 | COI-SD | 143 bp | 106 bp | 8/8 |
| L207 | COI-LD | 284 bp | 247 bp | 8/6 |

[Short IDs](../../Data_S1/sequences/all_testing_primers.fasta) · [Project-prefixed IDs](../../Data_S1/sequences/MiOyster_S-L.fasta) · [Oligonucleotides](../../Data_S1/sequences/oligos.csv) · [Version crosswalk](../../Data_S1/sequences/name_crosswalk.tsv)

Both FASTA downloads contain the same eight oligonucleotides. Cite the version because v1 used some IDs for different sequences. All four pairs are computational candidates. The COI union combines separate searches by database record. Table S5 gives the sensitivity to the pairing rule.

## Figures

| Topic | Vector files |
|---|---|
| Primer positions | [Fig. 1 · 16S](figures/Fig1.pdf) · [Fig. 2 · COI](figures/Fig2.pdf) |
| Matches and insert identity | [Fig. 3](figures/Fig3.pdf) · [Fig. 4](figures/Fig4.pdf) · [By genus](figures/Fig4_by_genus.pdf) |
| External comparison | [Fig. 5](figures/Fig5.pdf) |
| Coverage by reference label | [Fig. S1](figures/FigS1.pdf) · [Fig. S2](figures/FigS2.pdf) |
| Binding sites | [16S-S](figures/16S-S.pdf) · [16S-SD](figures/16S-SD.pdf) · [COI-SD](figures/COI-SD.pdf) · [COI-LD](figures/COI-LD.pdf) |

## Reproducing the release

Use a working copy of the repository. Run the commands below in `publications/submission/`. The scripts read [Data S1](../../Data_S1/) from the repository root and overwrite regenerated files. The [original v2.2 archive](https://github.com/GUIBA-EX/MiOyster/tree/v2.2) preserves the earlier derivation scripts and TIFF exports. The manuscript layout follows [MiCucumber](https://github.com/GUIBA-EX/MiCucumber/tree/265b473).

### Verify the distributed files

Use Python 3.12 in a virtual environment. Install Poppler for `pdftotext` and `pdftoppm`. These checks use the supplied documents, figures and record-level tables.

```sh
python3 -m pip install -r source/requirements.txt
python3 source/verify_release.py
python3 source/verify_benchmark.py
```

### Rebuild the figures and documents

The plotting scripts use Arial and Courier New at the macOS font paths. Document generation requires Pandoc and LibreOffice. Set `PLOT_PY` to the plotting interpreter if it differs from `python3`.

```sh
python3 source/catalogue.py
python3 source/audit.py
python3 source/draw_binding.py
sh source/render_figures.sh
python3 source/build_docx.py
soffice --headless --convert-to pdf --outdir docs docs/*.docx
python3 source/build_pdf.py
```

The catalogue and audit steps regenerate the ID exports, S18 and S22. Check pagination in `docs/` before the last step, which embeds vector figures in the PDFs under `vector/`. The inspected Word and PDF files are distributed alongside this guide.

### Repeat the external comparison

The [scanner](source/scan.cpp) and [43 complete reference genomes](../../Data_S1/reference_panel.tsv.gz) are included. To regenerate S24–S30, use a C++17 compiler and the species-labelled UNIQ SINTAX libraries from [MIDORI2 GB275](https://doi.org/10.5281/zenodo.25783633). Extract the two files below from `SINTAX_sp/uniq/` in `MIDORI2_GB275_SINTAX_sp.zip`. Set `DB` to their directory and `WORK` to a fresh directory with at least 4 GB free.

| Library | Local filename | Expected records |
|---|---|---:|
| `MIDORI2_UNIQ_NUC_SP_GB275_lrRNA_SINTAX.fasta.gz` | `lrRNA.gz` | 475,603 |
| `MIDORI2_UNIQ_NUC_SP_GB275_CO1_SINTAX.fasta.gz` | `CO1.gz` | 3,240,715 |

```sh
python3 source/benchmark_scan.py "$DB" "$WORK"
python3 source/benchmark_tables.py "$WORK"
python3 source/benchmark_overlap.py "$WORK"
python3 source/verify_benchmark.py
python3 source/draw_benchmark.py
```

The scanner checks the record totals. The barcode comparison uses the original 70–450 bp range. The separate diagnostic check allows products up to 600 bp. [Data S1](../../Data_S1/README.md) describes the comparison groups, denominators and LCO1490 assumption.
