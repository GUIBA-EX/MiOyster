# MiOyster, a set of mitochondrial PCR primers for metabarcoding environmental DNA from cupped oysters

**Fei Xia**, The University of Tokyo, Japan

**Version 2.2** compares four MiOyster pairs with eight external barcode pairs. The five species-specific diagnostic comparisons are reported separately. [Previous preprint](https://github.com/GUIBA-EX/MiOyster/tree/v2.1/publications/submission) · [Primer sources](../../Data_S1/S23_benchmark_primers.tsv) · [Comparison data](../../Data_S1/S24_benchmark.tsv)

[Manuscript PDF](MiOyster_v2.pdf) · [Word](MiOyster_v2.docx) · [Source](MiOyster_v2.md) · [Supporting Information S1](Supplementary.pdf) · [Supporting Information Word](Supplementary.docx) · [Data S1](../../Data_S1/README.md)

| Earlier code | Final pair | Product | Insert | Degeneracy F/R |
|---|---|---:|---:|---:|
| 16S-A5 | 16S-S | 148 bp | 105 bp | 1/1 |
| 16S-A6 | 16S-SD | 143 bp | 105 bp | 1/8 |
| S303 | COI-SD | 143 bp | 106 bp | 8/8 |
| L207 | COI-LD | 284 bp | 247 bp | 8/6 |

[FASTA](../../Data_S1/sequences/primers.fasta) · [Oligonucleotides](../../Data_S1/sequences/oligos.csv) · [Version crosswalk](../../Data_S1/sequences/name_crosswalk.tsv) · [Pairwise identity by genus](figures/Fig4_by_genus.pdf)

Use [short IDs](../../Data_S1/sequences/all_testing_primers.fasta) or [project-prefixed IDs](../../Data_S1/sequences/MiOyster_S-L.fasta) for the same eight oligonucleotides. The archived v1 set reused some names for different sequences. Cite the version or commit.

The four primary pairs are computational candidates. The alternative COI pairs are included in the comparison tables only. The two COI results are aggregated by database record after separate searches. See Table S5 for sensitivity to the pairing rule.

[Fig. 1, 16S positions](figures/Fig1.pdf) · [Fig. 2, COI positions](figures/Fig2.pdf) · [Fig. 3, matching](figures/Fig3.pdf) · [Fig. 4, insert identity](figures/Fig4.pdf) · [Fig. S1, coverage by label](figures/FigS1.pdf)

[16S-S binding sites](figures/16S-S.pdf) · [16S-SD binding sites](figures/16S-SD.pdf) · [COI-SD binding sites](figures/COI-SD.pdf) · [COI-LD binding sites](figures/COI-LD.pdf)

[Fig. 5, matched comparisons](figures/Fig5.pdf) · [Fig. S2, reference labels](figures/FigS2.pdf)

## Reproducing the figures and documents

The supplied tables and figure sources are sufficient to regenerate the figures. The original MIDORI2 libraries are not bundled. The manuscript and plots follow the MiCucumber layout and plotting scripts at commit 265b473. Use `publications/submission/` as the working directory. The scripts read `Data_S1/` at the repository root.

1. Use `python source/catalogue.py` to regenerate the short and prefixed catalogues. Use `python source/draw_binding.py` with ReportLab, Poppler and macOS Arial and Courier New fonts for the four binding plates. Run `python source/audit.py` to check primer files and counts and regenerate S18 and S22. Run `sh source/render_figures.sh` with Python, Matplotlib, NumPy, Pillow and Arial installed. Set PLOT_PY if the plotting environment is separate.
2. Run `python source/build_docx.py` with Pandoc, python-docx and Pillow. Export both documents in docs to PDF using LibreOffice and verify pagination before running `python source/build_pdf.py` with pypdf. This replaces image objects with the corresponding vector figures. The distributed files in the package root are the inspected exports.
3. Run `python source/verify_release.py` with python-docx, pypdf and Poppler to check the release. The original scan archives MiOyster_v2_d8, MiOyster_COI_d8, the MiOyster checkout at 336cafc and work directories are required only for the upstream derivation scripts assemble.py, panels.py and common_panel.py. The alignment step used Biopython 1.87 and MAFFT 7.526.

The analyses use the MIDORI2 GB275 release and the original MiOyster reference panel described in the manuscript. The manuscript files are versioned separately from the primer IDs.

## Reproducing the external comparison

Run `python source/verify_benchmark.py` to check the distributed results without downloading the reference libraries. The analysis used the [MiOyster scanner](https://github.com/GUIBA-EX/MiOyster/blob/336cafcb35938365902aab130ecfc6c20b3ca30a/scripts/scan.cpp), Python 3.12, Biopython 1.87 and C++17.

To repeat the scans, obtain the two species-labelled UNIQ SINTAX libraries in [MIDORI2 GB275](https://doi.org/10.5281/zenodo.25783633). In MIDORI2_GB275_SINTAX_sp.zip, the files under SINTAX_sp/uniq/ have names of the form MIDORI2_UNIQ_NUC_SP_GB275_lrRNA_SINTAX.fasta.gz or the CO1 equivalent. Keep the original gzip bytes, name the files lrRNA.gz and CO1.gz, and place both in a directory designated by DB. The scanner checks their SHA-256 values. REPO is the path to the MiOyster checkout containing the original data panels and scripts. WORK is a fresh temporary directory with at least 4 GB available. Use a working copy of the release because the table scripts regenerate the result files.

```sh
python3 source/benchmark_scan.py "$REPO" "$DB" "$WORK"
python3 source/benchmark_tables.py "$WORK"
python3 source/benchmark_overlap.py "$REPO" "$WORK"
python3 source/verify_benchmark.py
python3 source/draw_benchmark.py
```

The barcode comparison uses the original 70–450 bp scanner. The separate diagnostic check uses a copy with the upper length limit raised to 600 bp. Data S1 describes the source tables, taxonomic scope, denominators and LCO1490 assumption.
