[MiOyster](../../README.md) · [16S](../../16S.md)

# MiOyster COI ｜ 广义牡蛎属海水 eDNA 宏条形码

[新旧名称对照](sequences/id_map.csv) · 采用 `MiOyster-标记-长度档[D]_方向`。XS、S、L 分别表示超短、短和长，D 表示简并。SD-Mix 用 F1–F5、R1–R5 表示组分，Fv01–Fv11、Rv01–Rv16 表示去重变体。

[English](README.md) · [离线报告与 ASV 检索](MiOyster_COI.html) · [SD-Mix 去重变体](sequences/pool_unique.csv) · [单对引物表](sequences/primer_pairs.csv) · [方法与来源](docs/METHODS.md)

**2026-12-19，计算候选。** 在已有 MiOyster 16S 方案上补充线粒体 COI。目标为广义 *Crassostrea*，含 *Magallana*。印太 10 个目标种优先评估 **SD-Mix**，只用一对简并引物时选 **SD**，兼顾大西洋支系时可另评估 **LD**。三方案分别统计。所有序列按 5′→3′ 给出，无接头或标签。尚无组织、混合模板或海水验证。

## 印太短片段组合 MiOyster-COI-SD-Mix

|编号|正向 F|反向 R|
|---|---|---|
|1|`TAATGCTTCAAGTAGCAGAYATAC`|`ACTCCRTGATAAGAGTAAGTYGA`|
|2|`GCTTCWAGTAGCAGACATGC`|`ACYCCATGATAAGAGTARGTTGA`|
|3|`GCTTCAAGTWGCRGATATGC`|`AAACRCCATGATAAGARTAAGTTGA`|
|4|`TTAATACTTYAAGTTGCAGATATGC`|`CTCCATGRTAGGAGTAAGTKGA`|
|5|`ATACTTCAAGTAGCGGATATGC`|`CCCGTGATAGGAGTAAGTTGA`|

编号只供定位。每条 F 均与每条 R 配对计算，25 种组合的 3′ 端位置相同，5′ 端有长短差异。总长 160–169 bp，去引物后统一为 119 bp。热力学按 [11 条 F 与 16 条 R 的非简并变体](sequences/pool_unique.csv)分别等摩尔计算。[10 条简并表达](sequences/pool_oligos.csv)及 [FASTA](sequences/pool.fasta)便于核查。R1 和 R2 有一个相同变体，直接等量混合 10 条简并引物会改变变体比例。两份清单表达同一方案，请勿重复计入。SD-Mix 的命中为并集，未模拟扩增竞争。

## 单对候选

|名称|F|R|总长 / 内区 bp|F / R 简并度|
|---|---|---|---:|---:|
|MiOyster-COI-SD|`ATGCTTCWAGTWGCAGAYATRC`|`CYCCATGATARGAGTAAGTBGA`|163 / 119|16 / 12|
|MiOyster-COI-LD|`TYAGGTCTCTTATTCGYTGRAG`|`GGAGGGTARATTGTYCAYCC`|295 / 253|8 / 8|

[单对 FASTA](sequences/primers.fasta) · [单对寡核苷酸 CSV](sequences/oligos.csv) · [全部非简并变体来源](sequences/concrete_variants.tsv)。R = A/G，Y = C/T，W = A/T，K = G/T，B = C/G/T。下图以 *M. gigas* KJ855241.1 为坐标基准。

![COI 坐标](figures/amplicon_regions.svg)

## 结果与限制

[完整参考比较](results/comparison.tsv)与[分层合并统计](results/coverage.tsv)均按层、名称和整条参考序列去重。完全匹配要求双端零错配。WC2 允许每端最多 2 个替换，3′ 末三位必须兼容。下表的印太完整集有 9 个明确种名，*M. dianbaiensis* 由片段补充。大西洋为 *C. tulipa* 与 *C. virginica*。缺失位点且无命中的片段为未知。

|方案|印太完整完全|印太合并完全|印太合并 WC2|印太未知|大西洋合并 WC2|其他牡蛎完整 WC2|
|---|---:|---:|---:|---:|---:|---:|
|SD-Mix|41/41|1,776/1,882|1,876/1,882|162|0/231|1/45|
|SD|35/41|1,499/1,881|1,874/1,881|163|0/235|1/45|
|LD|20/41|581/1,240|1,235/1,240|804|88/88|2/45|

- **物种差异。** SD-Mix 在 10 个印太标签均有完全匹配。*M. bilineata*、*M. dianbaiensis*、*M. nippona* 分别为 177/195、12/13、7/7，SD 均为 0。两短版在 1,881 条共同可评价的印太序列上均完全匹配 1,474 条，仅 SD-Mix 完全匹配 301 条，仅 SD 完全匹配 25 条。LD 在跨洋核心的完整线粒体上为 20/43 完全匹配、43/43 WC2。LD 对大西洋两种没有完全匹配，另有 150 条大西洋参考不可评价。*C. mangle* 仍缺合格 COI 记录。[逐种数据](results/species.tsv) · [共同分母](results/common_panel.tsv)
- **背景风险。** 三方案均命中标注为 *Alectryonella plicatula* 的 NC_056354.1，其 COI 与 *M. gigas* KJ855241.1 全长一致。SD-Mix、SD、LD 还分别命中 1、1、44 条去重 *Talonostrea* 片段。允许 G–T 配对时，SD-Mix 在 1,766 条其他牡蛎片段中的命中由 3 增至 44，SD 由 3 增至 5。三方案在 436 条科外完整参考、215 条珍珠贝片段和 2,337 条 MiCucumber 背景中均无 WC2 命中。范围有限，无法据此断言属特异性。[区域复查](results/regional.tsv)
- **与 16S 互补。** 同一批完整记录的 *M. gigas* 和 *M. angulata* 在短 COI、LD、MiOyster-16S-SD 内区分别相差 1–2、6–9、2–3 nt。加入片段后，短 COI 仍有 3 种、LD 有 2 种内区同时带这两个种名。保留多标签并核对凭证，必要时只报告种组。COI 和 16S 均为线粒体标记，不能提供两份独立的核遗传证据。[配对距离](results/distances.tsv) · [共享内区](results/shared_inserts.tsv)

![单对方案的逐位匹配](figures/base_matching.svg)

离线报告内可粘贴去引物序列进行双向精确查询。批量查询与复算命令见 [README](README.md)。计算结果来自设计参考集，未验证独立环境样本的灵敏度、特异性或相对丰度。
