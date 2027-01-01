# MiOyster 16S 与 COI 引物总表（旧版 v1）

当前版本请见 [Data S1](../Data_S1/sequences/)。部分同名引物序列已变更。

按 [MiCucumber](https://github.com/GUIBA-EX/MiCucumber/blob/main/sequences/all_testing_primers.csv) 的长度档和 [MiPhyllo](https://github.com/GUIBA-EX/MiPhyllo) 的标记与方向分隔方式，统一使用 `MiOyster-标记-长度档[D]_方向`。例如 `MiOyster-16S-SD_F`。XS、S 和 L 依次为超短、短和长片段，D 表示简并方案，F 和 R 表示正向与反向。SD-Mix 是同一短窗口的混合方案。上述长度档用于本项目内的相对分组。

|原名|现名|总长 / 去引物内区 bp|
|---|---|---:|
|MiOyster-XS|MiOyster-16S-XS|139 / 95|
|MiOyster-XSD|MiOyster-16S-XSD|139 / 95|
|MiOyster-S|MiOyster-16S-S|162 / 122|
|MiOyster-SD|MiOyster-16S-SD|162 / 122|
|MiOyster-COI-SD|MiOyster-COI-SD|163 / 119|
|MiOyster-COI-GD|MiOyster-COI-LD|295 / 253|
|MiOyster-COI-Mix|MiOyster-COI-SD-Mix|160–169 / 119|

- [方案与组成](primer_sets.csv) 包含 6 对单独引物与 1 套混合组。每套分别评估。
- [引物清单](all_testing_primers.csv)与 [FASTA](all_testing_primers.fasta) 包含 22 条按用途命名的引物，均按 5′→3′ 表示，无接头。按碱基序列去重后有 [20 条](unique_oligos.csv)。16S 中 S 和 SD 共用一条 R，XS 和 XSD 共用一条 F。unique_oligo_id 指向对应的唯一序列。
- [SD-Mix 变体表](COI_SD-Mix_variants.csv) 展开 F1–F5、R1–R5 并去重，得到 Fv01–Fv11 和 Rv01–Rv16。它们和总表中的 10 个 Mix 组分表达同一方案，不应重复计入。R1 与 R2 共有一个变体。
- [新旧名称对照](id_map.csv) 包含方案名、方向引物和展开变体。项目根目录的 scripts/lookup.py 均支持旧方案名，输入文件请按新文件名指定。

候选尚未经过湿实验验证。
