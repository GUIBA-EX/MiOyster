# MiOyster project files

**Current version** · [Primers](Data_S1/sequences/) · [Preprint and figures](publications/submission/) · [Data S1](Data_S1/)

Version 2.2 adds the external primer comparison. [Version 2.1](https://github.com/GUIBA-EX/MiOyster/tree/v2.1) introduced 16S-S. [Version 2](https://github.com/GUIBA-EX/MiOyster/tree/v2) preserves the three-pair catalogue, preprint and supporting files.

## Archived v1 files

[English overview](README.md) · [中文说明](README.zh-CN.md)

The [English preprint and supporting files](publications/README.md) include the [article](publications/MiOyster_preprint.pdf), [supplement](publications/Supplementary.pdf), [individual matching plates](publications/matching/README.md), [downloadable tables](publications/tables/) and [reproducible figure scripts](publications/source/).

The repository follows the primary-marker layout of [MiCucumber](https://github.com/GUIBA-EX/MiCucumber). The root holds the 16S analysis and shared exports. [markers/COI](markers/COI) contains the COI analysis. Each marker retains its own coordinates, primer design files, background reference sets and raw scan results.

| Resource | 16S | COI |
|---|---|---|
| Design notes | [16S](16S.md) | [COI](markers/COI/README.md) |
| Frozen reference metadata | [Manifest](data/manifest.tsv) | [Manifest](markers/COI/data/manifest.tsv) |
| Primer sequences | [16S](sequences/primer_pairs.csv) | [COI pairs](markers/COI/sequences/primer_pairs.csv) and [Mix](markers/COI/sequences/pool.tsv) |
| Coverage by species | [16S](results/species.tsv) | [COI](markers/COI/results/species.tsv) |
| Shared insert labels | [16S](results/shared_inserts.tsv) | [COI](markers/COI/results/shared_inserts.tsv) |
| Independent scan checks | [16S](results/crosscheck.json) | [COI](markers/COI/results/crosscheck.json) |
| Marker reports | [16S](MiOyster.html) | [COI](markers/COI/MiOyster_COI.html) |

## Shared outputs

[report.html](report.html) embeds the two reports, the combined primer files and the summary table. Download it once and open it in a local browser. [scripts/integrate.py](scripts/integrate.py) verifies the identity of the 90 complete oyster references before combining the results. [marker_comparison.csv](results/marker_comparison.csv) uses the same reference denominator for each complete-record column. WP_combined columns include additional fragments and assemblies with marker-specific eligibility rules.

The root [primer catalogue](sequences/all_testing_primers.csv) and [FASTA](sequences/all_testing_primers.fasta) retain all directional IDs. [unique_oligos.csv](sequences/unique_oligos.csv) retains the first ID per sequence. The root [ID map](sequences/id_map.csv) includes both markers. Batch lookup uses the selected marker's own WC2 library. All reports, names and input dates refer to the 19 December 2026 snapshot.

## Offline validation

Run the following commands from the repository root. The first command uses the Python standard library. The second requires Biopython and queries all seven libraries. The final command checks the supplied files before regeneration. On Linux, replace shasum -a 256 with sha256sum.

```sh
python3 scripts/verify.py
python3 scripts/verify.py --lookup
shasum -a 256 -c SHA256SUMS
```

## Reproduction

Python 3.10–3.12, a C++17 compiler and gzip are required. Install the dependencies and use the frozen data. The analysis does not need a network connection after installation.

```sh
python3 -m pip install -r requirements.txt
sh scripts/rebuild.sh
```

To rebuild only 16S, use `sh scripts/rebuild_16S.sh`. To rebuild only COI, use `(cd markers/COI && sh scripts/rebuild.sh)`. After either individual rebuild, run `python3 scripts/integrate.py` and `python3 scripts/verify.py` to update and check the shared outputs. If primer3-py is installed in a separate environment, set THERMO_PYTHON to its absolute Python executable or wrapper path. Compressor versions can change the byte representation of regenerated gzip files. Keep the original checksums for the downloaded snapshot.

The [16S methods](docs/METHODS.md) and [COI methods](markers/COI/docs/METHODS.md) explain record provenance, name mapping, design tiers, controls, matching rules and limitations. GenBank records retain their original accession identifiers. The database snapshots and re-used reference panels are attributed in those files.
