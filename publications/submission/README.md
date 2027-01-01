# MiOyster, a set of mitochondrial PCR primers for metabarcoding environmental DNA from cupped oysters

**Fei Xia**, The University of Tokyo, Japan

**Version 2.1** adds 16S-S. See the [paired 16S comparison](../../Data_S1/S22_16S_comparison.tsv) and the [previous three-pair release](https://github.com/GUIBA-EX/MiOyster/tree/v2).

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

## Reproducing the figures and documents

The supplied tables and figure sources are sufficient to regenerate the figures. The original MIDORI2 libraries are not bundled. The manuscript and plots follow the MiCucumber layout and plotting scripts at commit 265b473. Use `publications/submission/` as the working directory. The scripts read `Data_S1/` at the repository root.

1. Use `python source/catalogue.py` to regenerate the short and prefixed catalogues. Use `python source/draw_binding.py` with ReportLab, Poppler and macOS Arial and Courier New fonts for the four binding plates. Run `python source/audit.py` to check primer files and counts and regenerate S18 and S22. Run `sh source/render_figures.sh` with Python, Matplotlib, NumPy, Pillow and Arial installed. Set PLOT_PY if the plotting environment is separate.
2. Run `python source/build_docx.py` with Pandoc, python-docx and Pillow. Export both documents in docs to PDF using LibreOffice and verify pagination before running `python source/build_pdf.py` with pypdf. This replaces image objects with the corresponding vector figures. The distributed files in the package root are the inspected exports.
3. Run `python source/verify_release.py` with python-docx, pypdf and Poppler to check the release. The original scan archives MiOyster_v2_d8, MiOyster_COI_d8, the MiOyster checkout at 336cafc and work directories are required only for the upstream derivation scripts assemble.py, panels.py and common_panel.py. The alignment step used Biopython 1.87 and MAFFT 7.526.

The analyses use the MIDORI2 GB275 release and the original MiOyster reference panel described in the manuscript. The manuscript files are versioned separately from the primer IDs.
