[MiOyster](../../README.md) · [16S](../../16S.md)

# MiOyster COI · short mitochondrial markers for cupped oyster eDNA

[Name crosswalk](sequences/id_map.csv) · IDs follow `MiOyster-marker-size[D]_direction`. XS, S and L mean extra short, short and long. D indicates a degenerate pair. SD-Mix uses F1–F5 and R1–R5 for components and Fv01–Fv11 and Rv01–Rv16 for distinct variants.

[中文说明](README.zh-CN.md) · [Offline report and ASV lookup in Chinese](MiOyster_COI.html) · [Methods and sources](docs/METHODS.md) · [Primer pairs](sequences/primer_pairs.csv) · [SD-Mix variants](sequences/pool_unique.csv)

**Computational candidates, 19 December 2026.** These COI designs complement MiOyster 16S for *Crassostrea* sensu lato, including *Magallana*. No laboratory or environmental validation has been performed. Each design was assessed separately.

| Design | Forward 5′ to 3′ | Reverse 5′ to 3′ | Product / insert |
|---|---|---|---|
|MiOyster-COI-SD-Mix|[5 forward sequences](sequences/pool.tsv)|[5 reverse sequences](sequences/pool.tsv)|160–169 / 119 bp|
|MiOyster-COI-SD|ATGCTTCWAGTWGCAGAYATRC|CYCCATGATARGAGTAAGTBGA|163 / 119 bp|
|MiOyster-COI-LD|TYAGGTCTCTTATTCGYTGRAG|GGAGGGTARATTGTYCAYCC|295 / 253 bp|

All sequences are locus-specific and lack tails. R = A/G, Y = C/T, W = A/T, K = G/T and B = C/G/T. [Single-pair FASTA](sequences/primers.fasta) and [SD-Mix FASTA](sequences/pool.fasta) are separate.

![COI coordinates](figures/amplicon_regions.svg)

**SD-Mix** is the priority for testing across all ten Indo-Pacific species. Each forward sequence was scored against each reverse sequence. The union of 25 combinations matched 41/41 complete regional records and 1,776/1,882 evaluable regional references exactly. Another 162 regional records were unresolved. The model assumes equal amounts of the 11 unique forward and 16 unique reverse variants within each direction. R1 and R2 share one variant. An equal mixture of the ten IUPAC entries would change these proportions. The union ignores competition between oligos.

**SD** is the single-pair option for the same insert. It matched 35/41 regional complete records and 1,499/1,881 regional references exactly. It had no exact matches for *M. bilineata*, *M. dianbaiensis* or *M. nippona*. **LD** is an exploratory transoceanic alternative. It matched 20/43 complete core records exactly and 43/43 under WC2, which permits up to two substitutions per primer with the last three bases compatible. No Atlantic core sequence matched LD exactly.

Three short inserts and two LD inserts had both *M. gigas* and *M. angulata* labels after partial references were included. The whole COI sequence of NC_056354.1, labelled *Alectryonella plicatula*, equals that of KJ855241.1, labelled *M. gigas*. Preserve ambiguous assignments. COI and 16S share mitochondrial inheritance. See [species](results/species.tsv), [backgrounds](results/comparison.tsv), [shared sequences](results/shared_inserts.tsv) and [paired records](results/paired16S.tsv).

## Local use

From the `markers/COI` directory, supply primer-trimmed ASVs in FASTA. The example queries the included SD-Mix reference library. Replace the FASTA argument with your data and use the design name shown above. The script returns all labels and accession numbers for exact hits on either strand.

```sh
python3 scripts/lookup.py MiOyster-COI-SD-Mix sequences/MiOyster-COI-SD-Mix_inserts.fasta > example.tsv
```

Verify the delivered snapshot with `shasum -a 256 -c SHA256SUMS`. With Python 3.10–3.12, [dependencies](requirements.txt) and a C++17 compiler, run `sh scripts/rebuild.sh` to overwrite the derived files from frozen inputs. This uses the frozen MAFFT alignment. Optional refresh steps and methodological details are in [METHODS](docs/METHODS.md). These assessments reuse design data. They do not estimate field detection probabilities.
