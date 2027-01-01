[English](README.md) · **简体中文**

# MiOyster，一套用于广义巨牡蛎属环境 DNA 宏条形码分析的 PCR 引物

**Fei Xia**

东京大学新领域创成科学研究科先端生命科学专攻，日本千叶县柏市 277-8561

*通讯作者* [xf@g.ecc.u-tokyo.ac.jp](mailto:xf@g.ecc.u-tokyo.ac.jp)

**预印本** · [PDF](publications/submission/MiOyster_v2.pdf) · [Word](publications/submission/MiOyster_v2.docx) · [稿件源文件](publications/submission/MiOyster_v2.md) · [补充材料](publications/submission/Supplementary.pdf) · [Data S1](Data_S1/) · [引用](publications/submission/MiOyster_v2.bib)

**引物** · [引物对及片段长度](Data_S1/sequences/MiOyster_pairs_with_spans.csv) · [FASTA](Data_S1/sequences/all_testing_primers.fasta) · [CSV](Data_S1/sequences/all_testing_primers.csv) · [16S-S](Data_S1/sequences/16S-S.fasta) · [16S-SD](Data_S1/sequences/16S-SD.fasta) · [COI-SD](Data_S1/sequences/COI-SD.fasta) · [COI-LD](Data_S1/sequences/COI-LD.fasta)

> **版本 2.2.2** · [十二对引物横向比较](#34-与已发表及公开报告引物的比较) · [比较数据](Data_S1/S24_benchmark.tsv) · [文件与复现说明](publications/submission/README.md)
>
> 四对 MiOyster 引物与 v2.1 相同，v1 中部分同名引物序列不同。

**目录** · [摘要](#摘要) · [引言](#1-引言) · [方法](#2-材料与方法) · [结果](#3-结果) · [非目标扩增](#32-非目标扩增预测与匹配规则的影响) · [讨论](#4-讨论) · [结论](#5-结论) · [参考文献](#参考文献) · [逐对匹配图](#逐对匹配图) · [项目资源](#项目资源)

## 摘要

我们开发了 MiOyster，一套用于广义巨牡蛎属环境 DNA 宏条形码分析的 PCR 引物。其中两对靶向线粒体 16S rRNA 基因中相同的 105 bp 区段，另两对分别靶向细胞色素 c 氧化酶亚基 I（COI）基因中长 106 bp 和 247 bp 的区段。我们利用 43 条牡蛎完整线粒体基因组和 MIDORI2 数据库，对 MiOyster 与已发表论文及公开报告中的八对引物进行计算比较。每条引物最多允许两处错配，且 3′ 末端三个碱基须完全匹配。四对 MiOyster 引物均匹配全部 43 条线粒体基因组。在 MIDORI2 的 274 条可评估目标记录中，两对 16S 引物各匹配 273 条。COI 短片段引物匹配 2,226 条可评估目标记录中的 2,210 条，长片段引物匹配 1,561 条中的 1,552 条。每对引物在相应标记的全库中匹配 3 至 5 条非目标记录。在两对 COI 引物共同匹配的 1,538 条记录中，长片段有 358 种不同序列，短片段有 171 种。其中 3 种短片段序列和 2 种长片段序列同时见于标注为 *Magallana gigas* 和 *M. angulata* 的记录。

**关键词** 环境 DNA · 牡蛎科 · *Crassostrea* · *Magallana* · 引物特异性 · 条形码共享

## 1 引言

同一牡蛎礁上可共存多种壳形相近的牡蛎。台湾的 DNA 条形码研究将当地常见牡蛎的鉴定结果从 *Crassostrea gigas* 修订为 *C. angulata*（Hsiao et al. 2016）。广东牡蛎礁调查则结合 16S 和 COI 研究物种分布（Zhou et al. 2025）。这两个区段也为直接从环境中获取 DNA 的调查提供了基础。

已报道的引物用途各异。Gense 等（2021）鉴定海产品中的牡蛎，McDougall 和 Walker（2021）调查河口水体的牡蛎多样性，Shi 等（2024）为海洋软体动物设计了引物。在针对广义巨牡蛎属的调查中，同一礁区其他牡蛎属的 DNA 可能与目标信号竞争。

引物结合位点的变异影响模板扩增，两个结合位点之间的变异则有助于区分物种。较短的线粒体条形码适用于片段化 DNA（Meusnier et al. 2008），其物种分辨能力取决于扩增区段包含哪些变异位点。

我们为广义 *Crassostrea* 开发了 MiOyster（表 1）。我们比较了四对引物的目标覆盖率、非目标匹配数及条形码共享情况，并在同一批参考序列上将 MiOyster 与另外八对引物进行比较。

**表 1.** MiOyster 最终选用的四对引物。16S 坐标以 NC_001276.1 为准，COI 坐标以 KJ855241.1 的 COI 编码序列为准。坐标按各引物的 5′ 至 3′ 方向列出。

| 引物编号 | 序列（5′–3′） | 参考坐标 | 简并度 | 产物（bp） | 插入片段（bp） |
| --- | --- | --- | ---: | ---: | ---: |
| 16S-S_F | AAAGACCCCGTGCAACTTTG | 17,547–17,566 | 1 | 148 | 105 |
| 16S-S_R | GGCGTAACTTCTCCTATGATCGA | 17,694–17,672 | 1 | 148 | 105 |
| 16S-SD_F | GACCCCGTGCAACTTTG | 17,550–17,566 | 1 | 143 | 105 |
| 16S-SD_R | CGTARCTTCTCCTWKGATCGA | 17,692–17,672 | 8 | 143 | 105 |
| COI-SD_F | AAYGCATTTAGATTTTGRRT | 370–389 | 8 | 143 | 106 |
| COI-SD_R | GCAAGGTCYATRCARAC | 512–496 | 8 | 143 | 106 |
| COI-LD_F | AGRTCTCTTATTCGYTGRAG | 178–197 | 8 | 284 | 247 |
| COI-LD_R | ATTGTYCATCCTGCBCC | 461–445 | 6 | 284 | 247 |

S 和 L 分别表示短片段和长片段，D 表示该对引物含简并碱基。`_F` 和 `_R` 分别表示正向和反向引物。简并度为单条引物代表的序列种数。产物长度包含两端引物，插入片段长度不含引物。

[带项目前缀的 FASTA](Data_S1/sequences/MiOyster_S-L.fasta) · [带项目前缀的 CSV](Data_S1/sequences/MiOyster_S-L.csv) · [新旧编号对照](Data_S1/sequences/identifier_history.tsv)

## 2 材料与方法

### 2.1 引物组与参考序列

MiOyster 包含两对 16S 引物和两对 COI 引物，编号为 16S-S、16S-SD、COI-SD 和 COI-LD。对照表以 v1 标明原始版本。每条引物的简并度为各位点允许碱基种数的乘积，上限为 8。

我们从 MiOyster 原始参考集中选取了 43 条完整目标线粒体基因组，涵盖 11 个物种标签。引物筛选和比较还使用了 MIDORI2 GB275 中带物种标签的 UNIQ 库（Leray et al. 2022），其中 16S 库包含 475,603 条记录，COI 库包含 3,240,715 条记录。MIDORI2 与完整线粒体基因组参考集有部分登录号重合。

我们保留各参考集提供的名称，将 *Magallana* 纳入广义 *Crassostrea*。MIDORI2 目标集的 16S 部分有 309 条记录、18 个标签，COI 部分有 2,388 条记录、17 个标签。非目标记录包括 *Talonostrea*、两个目标属之外的其他牡蛎及归入其他已知科的记录。目标属内的其他或未定标签及科级归属未定的记录另计。

### 2.2 引物区段的选择

我们比较了不同结合位置、引物长度和多态位点的 IUPAC 编码。16S-S 和 16S-SD 的产物分别长 148 和 143 bp，均位于原来 162 bp 的区间内。两对引物覆盖相同的插入区，对应 NC_001276.1 的第 17,567–17,671 位（图 1）。两段 COI 产物分别长 143 和 284 bp（图 2），在 KJ855241.1 上重叠 92 bp。短片段的末端比长片段向后延伸 51 bp。

我们比较了 19 对 16S 候选引物，保留了针对同一插入区的一对非简并引物和一对简并引物。COI 最后一轮筛选包括 49 对短片段和 65 对长片段引物。原始 COI 短片段引物超过简并度上限，因此以符合上限的 SD-screen 和 LD-screen 作为筛选对照。熔解温度由 Primer3 估算（Untergasser et al. 2012）。筛选标准及参考坐标见补充材料 S1。

每对引物单独评估。合并两对 COI 的匹配结果时，每条记录只计一次。在 3,185 个组合中，优先保留筛选对照匹配到的全部目标记录，并尽量减少非目标匹配，再比较单对覆盖率、完全匹配数及结果对评分规则的敏感性。另保留 SD-alt 和 LD-alt 供比较。

### 2.3 目标与非目标匹配

在两条链上检索长度为 70–450 bp、碱基明确的产物。主规则要求每条引物最多有两处错配，且 3′ 末端三位完全匹配。另统计完全匹配和每条引物最多一处错配的结果。两项敏感性分析分别允许 G–T 配对或取消末端限制。每种规则下，同一条记录无论产生多少个产物均只计一次。

使用 Biopython 局部比对投射参考坐标（Cock et al. 2009）。记录覆盖所需区段或在主规则下产生匹配产物时，即可纳入评估。COI 并集要求至少一个区段可评估。通过包含序列坐标的记录编号追踪结合位点变化时新增和丢失的记录。

碱基频率图采用可评估的 16S 记录及同时覆盖两个 COI 区段的记录。每个标签最多展示两条，优先选取缺失位点最少的记录。横向比较时检索全部目标记录，非目标匹配在各标记全库中统计。另针对每个标记的四对牡蛎引物，仅比较同时覆盖四个窗口的记录（补充材料 S6–S7）。

![16S 引物位置与碱基频率](publications/submission/figures/Fig1.png)

**图 1.** 原始引物（SD v1）、16S-S（S）和 16S-SD（SD） 在 NC_001276.1 上的位置。箭头标示正向（F）和反向（R）引物位点。图中 35 条记录代表 18 个目标标签。颜色表示所示碱基在 274 条可评估记录中的频率。白色为缺口或未确定的碱基。

![COI 引物位置与碱基频率](publications/submission/figures/Fig2.png)

**图 2.** COI-SD 和 COI-LD 在 KJ855241.1 编码区上的位置。箭头标示正向（F）和反向（R）引物位点。图中 34 条记录代表 17 个目标标签。颜色表示所示碱基在覆盖两个 COI 区段的 1,558 条记录中的频率。白色为缺口或未确定的碱基。

### 2.4 条形码共享与序列一致性

去除引物后，按标签归纳相同的插入序列（Ficetola et al. 2010）。逐条比较 16S 插入序列，在两对 COI 引物共同匹配的记录上比较 COI 插入序列。每个标签选取最常见的插入序列，16S 用 MAFFT v7.526 比对（Katoh and Standley 2013），COI 直接比较。计算一致性时排除任一序列存在缺口的位点。

## 3 结果

### 3.1 完整线粒体基因组和公共参考记录的匹配情况

在 43 条完整线粒体基因组中，16S-S 完全匹配 37 条，16S-SD 完全匹配 43 条，COI-SD 和 COI-LD 分别完全匹配 21 和 14 条。每条引物最多允许一处错配时，两对 16S 引物均匹配 43 条，COI-SD 和 COI-LD 分别匹配 40 和 36 条。采用主规则时，四对引物均匹配全部 43 条记录（Data S1，S21）。

在 MIDORI2 的 274 条可评估目标记录中，16S-S 和 16S-SD 分别完全匹配 193 和 270 条。16S-SD 多出的 77 条完全匹配记录，在 16S-S 每条引物允许一处错配后均可匹配。此时两对引物均匹配相同的 273 条记录，仅漏掉一条 *M. gigas* 记录（图 S1，Data S1，S22）。COI-SD 和 COI-LD 的完全匹配数分别为 1,281/2,226 和 323/1,561。按主规则计算，四对引物的覆盖率均超过 99%（图 3、表 2）。 [S22](Data_S1/S22_16S_comparison.tsv)

两对 COI 引物合计匹配 2,224 条记录。其中 1,538 条为两对共有，672 条仅匹配 COI-SD，14 条仅匹配 COI-LD。相较各自的筛选对照，两对引物各自丢失的 3 条记录均由另一对补回（Data S1，S9）。

两对 COI 引物合并后保留了筛选对照的全部 2,102 条目标匹配，新增 122 条。其中 *C. virginica* 117 条、*C. tulipa* 4 条、*C. rhizophorae* 1 条。按主规则，COI-SD 匹配 *C. virginica* 的 194 条可评估记录中的 192 条。若每条引物最多允许一处错配，则一条也未匹配（图 S1）。

![目标覆盖率与非目标匹配](publications/submission/figures/Fig3.png)

**图 3.** （A）各引物对在可评估目标记录中的匹配比例。（B）相应 MIDORI2 库中的非目标匹配数。纵轴按 log₁₀（记录数 + 1）变换，刻度标注原始条数。连线连接三个错配上限的结果。SD-alt 和 LD-alt 为备选 COI 引物。最终引物的分母见表 2，全部引物的分母见 [Data S1](Data_S1/S1_assays.tsv)。

### 3.2 非目标扩增预测与匹配规则的影响

**表 2.** MIDORI2 的目标与非目标匹配。目标列为匹配记录数与该引物对可评估记录数之比。末行合并两对最终 COI 引物的结果，每条记录仅计一次。

| 引物对 | 完全匹配 | ≤1 处错配 | ≤2 处错配 | 非目标（≤2） |
| --- | ---: | ---: | ---: | ---: |
| 16S-S | 193/274 | 273/274 | 273/274 | 3 |
| 16S-SD | 270/274 | 273/274 | 273/274 | 3 |
| COI-SD | 1,281/2,226 | 1,837/2,226 | 2,210/2,226 | 5 |
| COI-LD | 323/1,561 | 1,165/1,561 | 1,552/1,561 | 4 |
| COI 并集 | 1,601/2,229 | 1,866/2,229 | 2,224/2,229 | 5 |

**逐对引物的非目标匹配记录数。** 主规则 WC2 要求 3′ 末端三位完全匹配，每条引物最多允许两处错配。前三个分类列相加即 WC2 合计。目标属内的其他标签另计。最右两列各自仅改变一项匹配规则。

| 引物对 | *Talonostrea* | 其他牡蛎科 | 其他科 | WC2 合计 | 目标属内另计 | 允许 G–T | 取消末端限制 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 16S-S | 0 | 2 | 1 | 3 | 14 | 41 | 396 |
| 16S-SD | 0 | 2 | 1 | 3 | 14 | 49 | 1,156 |
| COI-SD | 1 | 4 | 0 | 5 | 38 | 20 | 6 |
| COI-LD | 1 | 3 | 0 | 4 | 31 | 362 | 17 |

两对 COI 分别检索并按记录去重后，主规则、允许 G–T 配对、取消末端限制三种条件下的非目标匹配数依次为 **5、378 和 19**。

[逐对统计](Data_S1/S1_assays.tsv) · [非目标明细](Data_S1/S4_background.tsv) · [COI 并集](Data_S1/S6_combinations.tsv)

两对 16S 引物均匹配相同的 3 条非目标记录，原始设计则匹配 70 条。两对 COI 引物合并后的非目标匹配由筛选对照的 51 条降至 5 条，在保留全部筛选对照目标匹配的组合中最低。LD-screen 匹配而 COI-LD 未匹配的 46 条非目标记录中有 44 条属于 *Talonostrea*。这 46 条记录均覆盖修订后的区段。

允许 G–T 配对后，16S-S 和 16S-SD 的非目标匹配数分别增至 41 和 49 条。COI 筛选对照组合匹配 350 条，最终组合匹配 378 条，备选组合匹配 145 条，但备选组合丢失了原有的 5 条目标记录。仅取消末端匹配限制时，16S-S 和 16S-SD 的非目标匹配数分别增至 396 和 1,156 条（表 S5）。

### 3.3 不同标签间的条形码共享

在两套数据中，两对 16S 引物在每条匹配的目标记录上所得的插入序列均相同。对于 43 条线粒体基因组，两对 16S 引物均得到 14 种不同的插入序列，COI-SD 和 COI-LD 分别得到 17 和 20 种。每种插入序列只对应一个物种标签。

在 MIDORI2 中，三个区段均有条形码共享现象（表 3）。在两对 COI 引物共同匹配的 1,538 条记录中，长片段有 358 种不同的插入序列，短片段有 171 种。其中 3 种短片段和 2 种长片段同时标注为 *M. gigas* 和 *M. angulata*。图 4 展示了三个区段的属内序列一致性。

3 条 16S 非目标记录的插入序列均与 *M. gigas* 共享。4 条 COI 非目标记录在参考坐标 178–591 之间与目标记录连续 414 bp 完全相同，覆盖两段 COI 产物。

**表 3.** 完整线粒体基因组和 MIDORI2 中的条形码共享情况。前四行基于同一批 43 条基因组，末两行基于同一批 1,538 条 COI 记录。每种插入序列计一次。末列统计 *M. gigas* 与 *M. angulata* 共享的插入序列种数。

| 参考集 | 引物对 | 记录数 | 插入序列种数 | 多标签共享 | 两物种共享 |
| --- | --- | ---: | ---: | ---: | ---: |
| 线粒体基因组 | 16S-S | 43 | 14 | 0 | 0 |
| 线粒体基因组 | 16S-SD | 43 | 14 | 0 | 0 |
| 线粒体基因组 | COI-SD | 43 | 17 | 0 | 0 |
| 线粒体基因组 | COI-LD | 43 | 20 | 0 | 0 |
| MIDORI2 | 16S-S | 273 | 58 | 5 | 1 |
| MIDORI2 | 16S-SD | 273 | 58 | 5 | 1 |
| MIDORI2 | COI-SD | 1,538 | 171 | 8 | 3 |
| MIDORI2 | COI-LD | 1,538 | 358 | 12 | 2 |

![属内条形码序列一致性](publications/submission/figures/Fig4.png)

**图 4.** *Crassostrea* 和 *Magallana* 属内代表性插入序列的两两一致性。第一行对应两对 16S 引物。每个面板中，每个数据库标签选取一条代表序列。横纵轴顺序一致，所有面板均采用 50%–100% 的色标。记录编号见 Data S1 的 S20。

### 3.4 与已发表及公开报告引物的比较

我们将八对外部引物与 MiOyster 一起检索（表 S7–S8）。全部十二对引物均使用相同的 43 条完整线粒体基因组评估。对于每个标记的四对牡蛎引物，另外选取在 MIDORI2 中同时覆盖四个窗口的记录。是否纳入共同区段比较仅取决于能否定位窗口，与引物能否匹配无关。非目标记录按各自标记的全库统计（图 5）。

在完整 16S 库中，Gense 等（2021）的牡蛎引物（下称 Gense-Oys）匹配 276 条目标记录，MiOyster 两对各匹配 273 条，双方共有 267 条。仅被 Gense-Oys 匹配的 9 条记录均无法定位 MiOyster 窗口。限定在共同覆盖的 248 条记录时，两对 MiOyster 引物均匹配 248 条，Gense-Oys 匹配 247 条，Ostreid_16S 匹配 242 条。Gense-Oys 匹配的 1,228 条非目标记录中，1,155 条为其他牡蛎。Ostreid_16S 的 1,067 条非目标记录均为其他牡蛎。

在同时覆盖四个 COI 窗口的 57 条记录中，MiOyster 两对均匹配 57 条，COI_oys 和 COI_sacc 分别匹配 19 条和 1 条（McDougall and Walker 2021）。COI_oys 在全库匹配的 109 条目标记录中，有 89 条 *M. gigas* 记录无法定位两段 MiOyster 窗口。COI_oys、COI_sacc、COI-SD 和 COI-LD 的非目标匹配数分别为 35,901、6,024、5 和 4。

按主规则，Shi 等（2024）的四对软体动物引物均未匹配目标记录（图 S2）。允许 G–T 配对后，MollCOI154 匹配 241 条目标记录，非目标匹配数从 2,900 增至 258,662。Wang 和 Guo（2008）的四条反向引物在 3′ 端附近刻意引入错配，因此其物种特异性检测另列于表 S9。

![MiOyster 与已有引物的比较](publications/submission/figures/Fig5.png)

**图 5.** （A）相同的 43 条完整线粒体基因组。（B）MIDORI2 共同覆盖窗口，16S 为 248 条记录，COI 为 57 条。横线表示未纳入这一项比较。（C）各标记全库的非目标匹配，横轴按 log₁₀（记录数 + 1）变换。每个面板右侧为每条引物最多允许两处错配时的记录数。粗体为 MiOyster。上五行为 16S，下七行为 COI。

**主规则 WC2 的比较结果。** 全库包括 309 条 16S 和 2,388 条 COI 目标记录，含部分序列。完整基因组和共同窗口两列分别使用同一批记录比较，横线表示该引物未纳入共同窗口比较。各组均以 MiOyster 的目标类群为准。Noosa 引物来自公开项目报告。

| 引物对 | 来源 | 完整基因组 | 共同窗口 | 全库目标记录 | 目标标签 | 全库非目标记录 |
|---|---|---:|---:|---:|---:|---:|
| **16S-S** | MiOyster | 43/43 | 248/248 | 273 | 18 | 3 |
| **16S-SD** | MiOyster | 43/43 | 248/248 | 273 | 18 | 3 |
| Gense-Oys | [Gense 2021](https://doi.org/10.3390/foods10112618) | 43/43 | 247/248 | 276 | 17 | 1,228 |
| Ostreid_16S | [Noosa 2021](https://noosabiosphere.org.au/wp-content/uploads/2021/12/FINAL-REPORT-Griffith-Oyster-NBRF-Project-Final-Report.pdf#page=20) | 42/43 | 242/248 | 242 | 16 | 1,067 |
| Moll16S | [Shi 2024](https://doi.org/10.1186/s12862-024-02265-8) | 0/43 | — | 0 | 0 | 576 |
| **COI-SD** | MiOyster | 43/43 | 57/57 | 2,210 | 17 | 5 |
| **COI-LD** | MiOyster | 43/43 | 57/57 | 1,552 | 17 | 4 |
| COI_oys | [Noosa 2021](https://noosabiosphere.org.au/wp-content/uploads/2021/12/FINAL-REPORT-Griffith-Oyster-NBRF-Project-Final-Report.pdf#page=20) | 13/43 | 19/57 | 109 | 5 | 35,901 |
| COI_sacc | [Noosa 2021](https://noosabiosphere.org.au/wp-content/uploads/2021/12/FINAL-REPORT-Griffith-Oyster-NBRF-Project-Final-Report.pdf#page=20) | 0/43 | 1/57 | 1 | 1 | 6,024 |
| MollCOI154 | [Shi 2024](https://doi.org/10.1186/s12862-024-02265-8) | 0/43 | — | 0 | 0 | 2,900 |
| MollCOI253 | [Shi 2024](https://doi.org/10.1186/s12862-024-02265-8) | 0/43 | — | 0 | 0 | 126 |
| MollCOI255 | [Shi 2024](https://doi.org/10.1186/s12862-024-02265-8) | 0/43 | — | 0 | 0 | 97 |

表 S9 分别列出 Wang 和 Guo 的五条物种特异性 COI 反向引物的匹配结果，其中四条在末端附近含有刻意引入的错配。计算时假定共同正向引物为 LCO1490，统计长度为 70–600 bp 的线粒体扩增产物。

[序列与来源](Data_S1/S23_benchmark_primers.tsv) · [五种匹配规则](Data_S1/S24_benchmark.tsv) · [目标记录](Data_S1/S25_targets.tsv) · [共同窗口](Data_S1/S30_oyster_windows.tsv)

<details>
<summary>图 S2 · 各目标标签的匹配情况</summary>

![Fig. S2](publications/submission/figures/FigS2.png)

数字为匹配记录数，颜色表示该标签所有记录中匹配的比例。

</details>

## 4 讨论

### 4.1 匹配规则影响引物覆盖率

两对 16S 引物的长度和简并度不同，扩增的条形码区段相同。16S-SD 的优势集中在完全匹配上，比 16S-S 多匹配 77 条记录。每条引物允许一处错配后，两对引物匹配了相同的 273 条记录。COI 对 *C. virginica* 的覆盖率则取决于是否允许第二处错配。在该物种的 194 条记录中，每条引物允许的错配数从一处增至两处时，COI-SD 的匹配数由 0 增至 192。

两对 16S 引物的选择性很大程度上来自 3′ 末端三个碱基的匹配要求。取消这一限制后，16S-S 和 16S-SD 的非目标匹配数从各 3 条分别增至 396 和 1,156 条。对于 COI，允许 G–T 配对后，筛选对照组合与最终组合的非目标匹配数排序发生逆转。混合样品中的引物偏倚还会影响读数与生物量之间的关系（Elbrecht and Leese 2015）。

### 4.2 条形码长度与参考序列取样

COI-LD 在 COI-SD 的基础上新增了 14 条目标记录，更明显的差异体现在序列多样性上。在共同匹配的 1,538 条记录中，COI-LD 的不同序列数超过 COI-SD 的两倍。两段插入序列仅重叠 55 bp（表 1），因此两对引物覆盖的 COI 区段和长度均有差异。

在 43 条线粒体基因组中，每种插入序列只对应一个物种标签。扩大到 MIDORI2 后，三个区段均出现不同标签共享序列的现象。Gagnaire 等（2018）报道了 *M. gigas* 和 *M. angulata* 在全基因组水平上的分化，而本研究发现两者共享两种 COI 长片段序列。携带这两种序列之一的读段与两个物种的匹配程度相同。

目标属以外的记录也存在条形码共享。4 条非目标记录与目标记录在连续 414 bp 的 COI 区段上完全相同。该区段覆盖 MiOyster 的两段 COI 扩增产物，包括引物结合位点及其间的条形码。

### 4.3 不同物种的参考序列覆盖情况

不同物种的参考序列覆盖情况差异明显。*M. gigas* 的 411 条记录中有 256 条可用于评估 COI-SD，*M. sikamea* 的 716 条记录则全部可用于评估。COI_oys 匹配的 109 条目标记录中，有 89 条来自 *M. gigas*，且均缺少 MiOyster 的两个 COI 区段。数据库中不同 COI 片段的分布解释了这些引物匹配记录差异的很大一部分。

选取同时覆盖四对牡蛎引物结合区的记录后，COI 和 16S 分别有 57 条和 248 条可供比较。在共同的 16S 参考集中，两对 MiOyster 引物与 Gense-Oys 的目标匹配数相差一条。更大的差异在于覆盖的分类范围。Gense-Oys 用于海产品中的牡蛎鉴定（Gense et al. 2021），其匹配的 1,228 条非目标记录中有 1,155 条来自其他牡蛎属。

## 5 结论

按主匹配规则，四对 MiOyster 引物在 MIDORI2 中各自匹配了超过 99% 的可评估目标记录，每对匹配 3 至 5 条非目标记录。两对 16S 引物从相同记录中获得了相同的条形码。COI 长片段的序列多样性最高，其中两种序列由 *M. gigas* 和 *M. angulata* 共享。

## 数据可用性

随文提供的 [Data S1](Data_S1/) 包含引物目录、逐条记录的匹配结果及插入序列比较。原始参考集和检索程序见 [MiOyster 旧版仓库](https://github.com/GUIBA-EX/MiOyster/tree/336cafcb35938365902aab130ecfc6c20b3ca30a)。MIDORI2 GB275 数据见 [Zenodo](https://doi.org/10.5281/zenodo.25783633)。 S23–S30 收录与外部引物的比较数据。

## 声明

**作者贡献**　Fei Xia 构思研究、指导分析并撰写稿件。

**经费**　本研究未获得专项经费。

**利益冲突**　作者声明无利益冲突。

**伦理**　本研究使用公开序列记录，未开展新的采样。

**人工智能辅助**　OpenAI Codex 协助编写分析脚本、核查数据、制作图件及起草稿件。作者对结果解释和最终文本负责。

## 参考文献

Cock PJA, Antao T, Chang JT, Chapman BA, Cox CJ, Dalke A, Friedberg I, Hamelryck T, Kauff F, Wilczynski B, de Hoon MJL (2009) Biopython: freely available Python tools for computational molecular biology and bioinformatics. Bioinformatics 25:1422–1423. <https://doi.org/10.1093/bioinformatics/btp163>

Elbrecht V, Leese F (2015) Can DNA-based ecosystem assessments quantify species abundance? Testing primer bias and biomass–sequence relationships with an innovative metabarcoding protocol. PLOS ONE 10:e0130324. <https://doi.org/10.1371/journal.pone.0130324>

Ficetola GF, Coissac E, Zundel S, Riaz T, Shehzad W, Bessière J, Taberlet P, Pompanon F (2010) An In silico approach for the evaluation of DNA barcodes. BMC Genomics 11:434. <https://doi.org/10.1186/1471-2164-11-434>

Folmer O, Black M, Hoeh W, Lutz R, Vrijenhoek R (1994) DNA primers for amplification of mitochondrial cytochrome c oxidase subunit I from diverse metazoan invertebrates. Molecular Marine Biology and Biotechnology 3:294–299.

Gagnaire PA, Lamy JB, Cornette F, Heurtebise S, Dégremont L, Flahauw E, Boudry P, Bierne N, Lapègue S (2018) Analysis of Genome-Wide Differentiation between Native and Introduced Populations of the Cupped Oysters Crassostrea gigas and Crassostrea angulata. Genome Biology and Evolution 10:2518–2534. <https://doi.org/10.1093/gbe/evy194>

Gense K, Peterseil V, Licina A, Wagner M, Cichna-Markl M, Dobrovolny S, Hochegger R (2021) Development of a DNA metabarcoding method for the identification of bivalve species in seafood products. Foods 10:2618. <https://doi.org/10.3390/foods10112618>

Hsiao ST, Chuang SC, Chen KS, Ho PH, Wu CL, Chen CA (2016) DNA barcoding reveals that the common cupped oyster in Taiwan is the Portuguese oyster Crassostrea angulata (Ostreoida; Ostreidae), not C. gigas. Scientific Reports 6:34057. <https://doi.org/10.1038/srep34057>

Katoh K, Standley DM (2013) MAFFT multiple sequence alignment software version 7: improvements in performance and usability. Molecular Biology and Evolution 30:772–780. <https://doi.org/10.1093/molbev/mst010>

Leray M, Knowlton N, Machida RJ (2022) MIDORI2: A collection of quality controlled, preformatted, and regularly updated reference databases for taxonomic assignment of eukaryotic mitochondrial sequences. Environmental DNA 4:894–907. <https://doi.org/10.1002/edn3.303>

McDougall C, Walker S (2021) Assessing natural resources in the Noosa Biosphere to restore a functional estuary. Final report. Noosa Biosphere Reserve Foundation, Australia. [Report](https://noosabiosphere.org.au/wp-content/uploads/2021/12/FINAL-REPORT-Griffith-Oyster-NBRF-Project-Final-Report.pdf)

Meusnier I, Singer GAC, Landry JF, Hickey DA, Hebert PDN, Hajibabaei M (2008) A universal DNA mini-barcode for biodiversity analysis. BMC Genomics 9:214. <https://doi.org/10.1186/1471-2164-9-214>

Shi X, Jiang Y, Cao L, Zeng C (2024) Development of environmental DNA metabarcoding primers for marine mollusks and comparison with published primers. BMC Ecology and Evolution 24:73. <https://doi.org/10.1186/s12862-024-02265-8>

Untergasser A, Cutcutache I, Koressaar T, Ye J, Faircloth BC, Remm M, Rozen SG (2012) Primer3—new capabilities and interfaces. Nucleic Acids Research 40:e115. <https://doi.org/10.1093/nar/gks596>

Wang H, Guo X (2008) Identification of Crassostrea ariakensis and related oysters by multiplex species-specific PCR. Journal of Shellfish Research 27:481–487. DOI 10.2983/0730-8000(2008)27[481:IOCAAR]2.0.CO;2.

Zhou Z, Qiu H, Chen Y, Qiu J, Zhang Y, Zhang J (2025) Species identity and spatial patterns of common oysters at oyster reefs of Guangdong, China. Frontiers in Marine Science 12:1602823. <https://doi.org/10.3389/fmars.2025.1602823>

## 逐对匹配图

上半部分展示各目标标签的代表性结合位点，下半部分展示非目标匹配。圆点表示与引物相容的碱基，橙色字母表示错配，浅青色标出 3′ 末端三位。两端均按引物自身的 5′→3′ 方向显示。 [S13](Data_S1/S13_binding_sites.tsv)

### 16S-S

[![16S-S_F / 16S-S_R](publications/submission/figures/16S-S.png)](publications/submission/figures/16S-S.pdf)

### 16S-SD

[![16S-SD_F / 16S-SD_R](publications/submission/figures/16S-SD.png)](publications/submission/figures/16S-SD.pdf)

### COI-SD

[![COI-SD_F / COI-SD_R](publications/submission/figures/COI-SD.png)](publications/submission/figures/COI-SD.pdf)

### COI-LD

[![COI-LD_F / COI-LD_R](publications/submission/figures/COI-LD.png)](publications/submission/figures/COI-LD.pdf)

## 项目资源

[稿件与复现说明](publications/submission/README.md) · [补充材料 Word](publications/submission/Supplementary.docx) · [补充材料源文件](publications/submission/Supplementary.md) · [图件](publications/submission/figures/) · [脚本](publications/submission/source/)

[坐标与片段长度](Data_S1/sequences/primer_pairs.csv) · [引物参数](Data_S1/sequences/oligos.csv) · [筛选代号及对照组](Data_S1/sequences/name_crosswalk.tsv)

**早期版本** · [v2.1](https://github.com/GUIBA-EX/MiOyster/tree/v2.1) · [v2](https://github.com/GUIBA-EX/MiOyster/tree/v2) · [v1](https://github.com/GUIBA-EX/MiOyster/tree/v1)

早期报告、中间文件和 TIFF 图件保存在 [v2.2 完整存档](https://github.com/GUIBA-EX/MiOyster/tree/v2.2)。四对最终版引物见[当前引物目录](Data_S1/sequences/)。
