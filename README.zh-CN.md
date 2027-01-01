[English](README.md) · **简体中文**

# MiOyster 广义巨牡蛎属环境 DNA 宏条形码线粒体 PCR 引物组

**Fei Xia**

东京大学新领域创成科学研究科先端生命科学专攻，日本千叶县柏市 277-8561

*通讯作者* [xf@g.ecc.u-tokyo.ac.jp](mailto:xf@g.ecc.u-tokyo.ac.jp)

[PDF](publications/submission/MiOyster_v2.pdf) · [Word](publications/submission/MiOyster_v2.docx) · [稿件源文件](publications/submission/MiOyster_v2.md) · [补充材料](publications/submission/Supplementary.pdf) · [Data S1](Data_S1/) · [引用](publications/submission/MiOyster_v2.bib)

**引物** · [引物对及片段长度](Data_S1/sequences/MiOyster_pairs_with_spans.csv) · [FASTA](Data_S1/sequences/all_testing_primers.fasta) · [CSV](Data_S1/sequences/all_testing_primers.csv) · [16S-S](Data_S1/sequences/16S-S.fasta) · [16S-SD](Data_S1/sequences/16S-SD.fasta) · [COI-SD](Data_S1/sequences/COI-SD.fasta) · [COI-LD](Data_S1/sequences/COI-LD.fasta)

> **版本 2.1** · 新增非简并引物 **16S-S**（原 16S-A5），保留 16S-SD、COI-SD 和 COI-LD。结果来自计算预测。[v2](https://github.com/GUIBA-EX/MiOyster/tree/v2) 保留原三对引物。[v1](https://github.com/GUIBA-EX/MiOyster/tree/v1) 中部分引物与本版同名，序列不同。

**目录** · [摘要](#摘要) · [引言](#1-引言) · [方法](#2-材料与方法) · [结果](#3-结果) · [非目标扩增](#32-非目标扩增预测与匹配规则的影响) · [讨论](#4-讨论) · [结论](#5-结论) · [参考文献](#参考文献) · [逐对匹配图](#逐对匹配图) · [项目资源](#项目资源)

## 摘要

利用环境 DNA（eDNA）调查广义巨牡蛎属时，引物结合位点的变异会影响检出范围，不同物种也可能共享同一条形码。我们评估了覆盖三个线粒体区段的四对 MiOyster 引物。其中两对引物位于同一 16S 条形码的两侧。在 43 条目标类群完整线粒体基因组中，非简并引物 16S-S 和简并引物 16S-SD 分别完全匹配 37 和 43 条，细胞色素 c 氧化酶亚基 I（COI）的短、长片段引物分别完全匹配 21 和 14 条。在 MIDORI2 的 274 条可评估目标记录中，16S-SD 完全匹配 270 条，16S-S 完全匹配 193 条。若每条引物允许一处错配且 3′ 末端三位完全匹配，两对 16S 引物均匹配相同的 273 条目标记录和 3 条非目标记录。将错配上限增至两处，结果不变。此时两对 COI 引物合并去重后，匹配 2,229 条目标记录中的 2,224 条，另匹配 5 条非目标记录。在两对 COI 引物共同匹配的 1,538 条记录中，长片段有 358 种不同的插入序列，短片段有 171 种。两个区段均存在 *Magallana gigas* 与 *M. angulata* 共享的条形码。对于同一 16S 条形码，选择不同引物会影响完全匹配率。条形码共享也限制了部分物种鉴定的可靠性。

**关键词** 环境 DNA · 牡蛎科 · *Crassostrea* · *Magallana* · 引物特异性 · 条形码共享

## 1 引言

同一牡蛎礁上可共存多种壳形相近的牡蛎。台湾的 DNA 条形码研究将当地常见牡蛎的鉴定结果从 *Crassostrea gigas* 修订为 *C. angulata*（Hsiao et al. 2016）。广东牡蛎礁调查则结合 16S 和 COI 研究物种分布（Zhou et al. 2025）。这两个区段也为直接从环境中获取 DNA 的调查提供了基础。

软体动物通用引物可以同时调查多个类群（Shi et al. 2024）。针对广义巨牡蛎属的调查还要兼顾目标物种间的变异，尽量减少与同一礁区其他牡蛎的匹配。参考序列取样范围过窄，可能高估引物的选择性。

序列变异所处的位置很重要。靠近引物 3′ 端的差异可能影响模板检出，而两个结合位点之间的差异有助于区分物种。较短的线粒体条形码适用于片段化 DNA（Meusnier et al. 2008），但缩短片段也可能丢失信息位点。用同一批参考序列比较不同区段，有助于区分条形码选择和取样差异各自的影响。

我们为广义 *Crassostrea* 开发了 MiOyster（表 1、2）。首先在同一批完整线粒体基因组上比较四对引物，随后利用规模更大的公共参考库评估匹配规则对目标覆盖率和非目标匹配数的影响，最后考察 COI 长片段能够多识别多少序列变异，以及能否区分共享短条形码的物种。

**表 1.** MiOyster 引物对及参考产物长度。前四行为最终选用的引物，其余为筛选对照、备选引物和原始 v1 引物。16S 参考序列为 NC_001276.1，COI 参考序列为 KJ855241.1 的 COI 编码区。

| 标记 | 分组 | 引物对 | 正向（5′–3′） | 反向（5′–3′） | bp |
| --- | --- | --- | --- | --- | --- |
| 16S | 最终 | S | AAAGACCCCGTGCAACTTTG | GGCGTAACTTCTCCTATGATCGA | 148 |
| 16S | 最终 | SD | GACCCCGTGCAACTTTG | CGTARCTTCTCCTWKGATCGA | 143 |
| COI | 最终 | SD | AAYGCATTTAGATTTTGRRT | GCAAGGTCYATRCARAC | 143 |
| COI | 最终 | LD | AGRTCTCTTATTCGYTGRAG | ATTGTYCATCCTGCBCC | 284 |
| COI | 筛选对照 | SD | TGCTTCWAGTWGCAGAYAT | CCATGATARGAGTAAGTBGA | 160 |
| COI | 筛选对照 | LD | AGRTCTCTTATTCGYTGRAG | GAGGGTARATTGTYCAYCC | 292 |
| COI | 备选 | SD | AYGCATTTAGATTYTGRGT | GCAAGGTCYATRCARAC | 142 |
| COI | 备选 | LD | ATGCTTSAAGTRGCRGA | CCYCCAACWGATCGYAT | 269 |
| 16S | v1 | SD | ARAAGACCCCGTGCAACTTTG | GCCTGTTATCCCCGGCGTA | 162 |
| COI | v1 | SD | ATGCTTCWAGTWGCAGAYATRC | CYCCATGATARGAGTAAGTBGA | 163 |
| COI | v1 | LD | TYAGGTCTCTTATTCGYTGRAG | GGAGGGTARATTGTYCAYCC | 295 |

S 和 L 分别表示短、长片段，D 表示至少一条引物含简并位点。去除两端引物后，两对 16S 引物的参考插入序列均为 105 bp，两对 COI 引物则分别为 106 和 247 bp。筛选对照为中间阶段的 COI 引物。原始 v1 的 COI 短片段引物仅用于历史比较，其简并度超过本版每条引物最多 8 种序列的上限。

**表 2.** 四对 MiOyster 引物的八条寡核苷酸。末列按引物方向列出参考坐标，括号内为 IUPAC 简并碱基所代表的序列种数。

| 引物对 | 编号 | 序列（5′–3′） | 坐标与简并度 |
| --- | --- | --- | --- |
| 16S-S | 16S-S_F | AAAGACCCCGTGCAACTTTG | 17,547–17,566 (1) |
| 16S-S | 16S-S_R | GGCGTAACTTCTCCTATGATCGA | 17,694–17,672 (1) |
| 16S-SD | 16S-SD_F | GACCCCGTGCAACTTTG | 17,550–17,566 (1) |
| 16S-SD | 16S-SD_R | CGTARCTTCTCCTWKGATCGA | 17,692–17,672 (8) |
| COI-SD | COI-SD_F | AAYGCATTTAGATTTTGRRT | 370–389 (8) |
| COI-SD | COI-SD_R | GCAAGGTCYATRCARAC | 512–496 (8) |
| COI-LD | COI-LD_F | AGRTCTCTTATTCGYTGRAG | 178–197 (8) |
| COI-LD | COI-LD_R | ATTGTYCATCCTGCBCC | 461–445 (6) |

后缀 `_F` 和 `_R` 分别表示正向和反向。编号可加项目前缀，例如 `COI-SD_F` 和 `MiOyster-COI-SD_F` 指同一条引物。Data S1 保留了四对引物与检索代号 16S-A5、16S-A6、S303 和 L207 的对应关系。旧版 v1 也使用 S、SD、LD 后缀，所指序列与本版不同。

[带项目前缀的 FASTA](Data_S1/sequences/MiOyster_S-L.fasta) · [带项目前缀的 CSV](Data_S1/sequences/MiOyster_S-L.csv) · [新旧编号对照](Data_S1/sequences/identifier_history.tsv)

## 2 材料与方法

### 2.1 引物组与参考序列

MiOyster 包含两对 16S 引物和两对 COI 引物，编号为 16S-S、16S-SD、COI-SD 和 COI-LD。对照表以 v1 标明原始版本。每条引物的简并度为各位点允许碱基种数的乘积，上限为 8。

首先在 MiOyster 原始参考集的 43 条目标类群完整线粒体基因组上比较四对引物，这些记录涵盖 11 个物种标签。随后检索 MIDORI2 GB275 的物种级 UNIQ 数据库（Leray et al. 2022），其中 16S 和 COI 各有 475,603 和 3,240,715 条记录。两套数据来源有部分登录号重叠。

我们保留各参考集提供的名称，将 *Magallana* 纳入广义 *Crassostrea*。MIDORI2 目标集的 16S 部分有 309 条记录、18 个标签，COI 部分有 2,388 条记录、17 个标签。非目标记录包括 *Talonostrea*、两个目标属之外的其他牡蛎及归入其他已知科的记录。目标属内的其他或未定标签及科级归属未定的记录另计。

### 2.2 引物区段的选择

我们比较了不同结合位置、引物长度和多态位点的 IUPAC 编码。16S-S 和 16S-SD 的产物分别长 148 和 143 bp，均位于原来 162 bp 的区间内。两对引物覆盖相同的插入区，对应 NC_001276.1 的第 17,567–17,671 位（图 1）。两段 COI 产物分别长 143 和 284 bp（图 2），在 KJ855241.1 上重叠 92 bp。短片段的末端比长片段向后延伸 51 bp。

我们比较了 19 对 16S 候选引物，保留了针对同一插入区的一对非简并引物和一对简并引物。COI 最后一轮筛选包括 49 对短片段和 65 对长片段引物。原始 COI 短片段引物超过简并度上限，因此以符合上限的 SD-screen 和 LD-screen 作为筛选对照。熔解温度由 Primer3 估算（Untergasser et al. 2012）。筛选标准及参考坐标见补充材料 S1。

每对引物单独评估。合并两对 COI 的匹配结果时，每条记录只计一次。在 3,185 个组合中，优先保留筛选对照匹配到的全部目标记录，并尽量减少非目标匹配，再比较单对覆盖率、完全匹配数及结果对评分规则的敏感性。另保留 SD-alt 和 LD-alt 供比较。

### 2.3 目标与非目标匹配

在两条链上检索长度为 70–450 bp、碱基明确的产物。主规则要求每条引物最多有两处错配，且 3′ 末端三位完全匹配。另统计完全匹配和每条引物最多一处错配的结果。两项敏感性分析分别允许 G–T 配对或取消末端限制。每种规则下，同一条记录无论产生多少个产物均只计一次。

使用 Biopython 局部比对投射参考坐标（Cock et al. 2009）。记录覆盖所需区段或在主规则下产生匹配产物时，即可纳入评估。COI 并集要求至少一个区段可评估。通过包含序列坐标的记录编号追踪结合位点变化时新增和丢失的记录。

碱基频率图采用所有可评估的 16S 记录和完整覆盖两段 COI 的记录。每个物种标签最多展示两条，优先选取缺失位点最少的记录。

![16S 引物位置与碱基频率](publications/submission/figures/Fig1.png)

**图 1.** 原始引物（SD v1）、16S-S（S）和 16S-SD（SD） 在 NC_001276.1 上的位置。箭头标示正向（F）和反向（R）引物位点。图中 35 条记录代表 18 个目标标签。颜色表示所示碱基在 274 条可评估记录中的频率。白色为缺口或未确定的碱基。

![COI 引物位置与碱基频率](publications/submission/figures/Fig2.png)

**图 2.** COI-SD 和 COI-LD 在 KJ855241.1 编码区上的位置。箭头标示正向（F）和反向（R）引物位点。图中 34 条记录代表 17 个目标标签。颜色表示所示碱基在覆盖两个 COI 区段的 1,558 条记录中的频率。白色为缺口或未确定的碱基。

### 2.4 条形码共享与序列一致性

去除引物后，按原有物种标签归纳相同的插入序列（Ficetola et al. 2010）。逐条核对两对 16S 引物所得插入序列是否相同。在 43 条线粒体基因组上比较全部三个区段，在两对 COI 引物共同匹配的 MIDORI2 记录上比较两段 COI。每个标签在每个区段选取最常见的插入序列构建一致性矩阵。16S 用 MAFFT v7.526 比对（Katoh and Standley 2013），COI 直接比较。计算两两一致性时排除任一序列存在缺口的位点。

## 3 结果

### 3.1 完整线粒体基因组和公共参考记录的匹配情况

在 43 条完整线粒体基因组中，16S-S 完全匹配 37 条，16S-SD 完全匹配 43 条，COI-SD 和 COI-LD 分别完全匹配 21 和 14 条。每条引物最多允许一处错配时，两对 16S 引物均匹配 43 条，COI-SD 和 COI-LD 分别匹配 40 和 36 条。采用主规则时，四对引物均匹配全部 43 条记录（Data S1，S21）。

在 MIDORI2 的 274 条可评估目标记录中，16S-S 和 16S-SD 分别完全匹配 193 和 270 条。16S-SD 多出的 77 条完全匹配记录，在 16S-S 每条引物允许一处错配后均可匹配。此时两对引物均匹配相同的 273 条记录，仅漏掉一条 *M. gigas* 记录（图 S1，Data S1，S22）。COI-SD 和 COI-LD 的完全匹配数分别为 1,281/2,226 和 323/1,561。按主规则计算，四对引物的覆盖率均超过 99%（图 3、表 3）。 [S22](Data_S1/S22_16S_comparison.tsv)

两对 COI 引物合计匹配 2,224 条记录。其中 1,538 条为两对共有，672 条仅匹配 COI-SD，14 条仅匹配 COI-LD。相较各自的筛选对照，两对引物各自丢失的 3 条记录均由另一对补回（Data S1，S9）。

两对 COI 引物合并后保留了筛选对照的全部 2,102 条目标匹配，新增 122 条。其中 *C. virginica* 117 条、*C. tulipa* 4 条、*C. rhizophorae* 1 条。按主规则，COI-SD 匹配 *C. virginica* 的 194 条可评估记录中的 192 条。若每条引物最多允许一处错配，则一条也未匹配（图 S1）。

![目标覆盖率与非目标匹配](publications/submission/figures/Fig3.png)

**图 3.** （A）各引物对在可评估目标记录中的匹配比例。（B）相应 MIDORI2 库中的非目标匹配数。纵轴按 log₁₀（记录数 + 1）变换，刻度标注原始条数。连线连接三个错配上限的结果。SD-alt 和 LD-alt 为备选 COI 引物。各组分母见表 3。

### 3.2 非目标扩增预测与匹配规则的影响

**表 3.** MIDORI2 的目标与非目标匹配。目标列为匹配记录数与该引物对可评估记录数之比。末行合并两对最终 COI 引物的结果，每条记录仅计一次。

| 引物对 | 完全匹配 | ≤1 处错配 | ≤2 处错配 | 非目标（≤2） |
| --- | ---: | ---: | ---: | ---: |
| 16S-S | 193/274 | 273/274 | 273/274 | 3 |
| 16S-SD | 270/274 | 273/274 | 273/274 | 3 |
| COI-SD | 1,281/2,226 | 1,837/2,226 | 2,210/2,226 | 5 |
| COI-LD | 323/1,561 | 1,165/1,561 | 1,552/1,561 | 4 |
| COI-SD-alt | 1,477/2,226 | 1,889/2,226 | 2,209/2,226 | 5 |
| COI-LD-alt | 1,120/2,218 | 1,725/2,218 | 2,191/2,218 | 5 |
| COI 并集 | 1,601/2,229 | 1,866/2,229 | 2,224/2,229 | 5 |

**逐对引物的非目标匹配记录数。** 主规则 WC2 要求 3′ 末端三位完全匹配，每条引物最多允许两处错配。前三个分类列相加即 WC2 合计。目标属内的其他标签另计。最右两列各自仅改变一项匹配规则。

| 引物对 | *Talonostrea* | 其他牡蛎科 | 其他科 | WC2 合计 | 目标属内另计 | 允许 G–T | 取消末端限制 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 16S-S | 0 | 2 | 1 | 3 | 14 | 41 | 396 |
| 16S-SD | 0 | 2 | 1 | 3 | 14 | 49 | 1,156 |
| COI-SD | 1 | 4 | 0 | 5 | 38 | 20 | 6 |
| COI-LD | 1 | 3 | 0 | 4 | 31 | 362 | 17 |

两对 COI 分别检索并按记录去重后，主规则、允许 G–T 配对、取消末端限制三种条件下的非目标匹配数依次为 **5、378 和 19**。这些数字表示数据库记录匹配数，实际样品中的扩增情况尚待验证。

[逐对统计](Data_S1/S1_assays.tsv) · [非目标明细](Data_S1/S4_background.tsv) · [COI 并集](Data_S1/S6_combinations.tsv)

两对 16S 引物均匹配相同的 3 条非目标记录，原始设计则匹配 70 条。两对 COI 引物合并后的非目标匹配由筛选对照的 51 条降至 5 条，在保留全部筛选对照目标匹配的组合中最低。LD-screen 匹配而 COI-LD 未匹配的 46 条非目标记录中有 44 条属于 *Talonostrea*。这 46 条记录均覆盖修订后的区段。

允许 G–T 配对后，16S-S 和 16S-SD 的非目标匹配数分别增至 41 和 49 条。COI 筛选对照组合匹配 350 条，最终组合匹配 378 条，备选组合匹配 145 条，但备选组合丢失了原有的 5 条目标记录。仅取消末端匹配限制时，16S-S 和 16S-SD 的非目标匹配数分别增至 396 和 1,156 条（表 S5）。

### 3.3 不同标签间的条形码共享

在两套数据中，两对 16S 引物在每条匹配的目标记录上所得的插入序列均相同。对于 43 条线粒体基因组，两对 16S 引物均得到 14 种不同的插入序列，COI-SD 和 COI-LD 分别得到 17 和 20 种。每种插入序列只对应一个物种标签。

在 MIDORI2 中，三个区段均有条形码共享现象（表 4）。在两对 COI 引物共同匹配的 1,538 条记录中，长片段有 358 种不同的插入序列，短片段有 171 种。其中 3 种短片段和 2 种长片段同时标注为 *M. gigas* 和 *M. angulata*。图 4 展示了三个区段的属内序列一致性。

3 条 16S 非目标记录的插入序列均与 *M. gigas* 共享。4 条 COI 非目标记录在参考坐标 178–591 之间与目标记录连续 414 bp 完全相同，覆盖两段 COI 产物。

**表 4.** 完整线粒体基因组和 MIDORI2 中的条形码共享情况。前四行基于同一批 43 条基因组，末两行基于同一批 1,538 条 COI 记录。每种插入序列计一次。末列统计 *M. gigas* 与 *M. angulata* 共享的插入序列种数。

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

## 4 讨论

### 4.1 匹配规则影响引物覆盖率

允许每条引物有一处错配时，两对 16S 引物从同一批记录中得到相同的条形码。要求完全匹配时，16S-SD 比 16S-S 多匹配 77 条记录。两对引物的长度和简并度均不同，无法单独判断简并度的影响。COI 新增的匹配主要来自 *C. virginica*，而在每条引物最多允许一处错配时，两对 COI 引物均未匹配该标签。

末端碱基也会影响对 两对 16S 引物选择性的判断。取消末端限制后，16S-S 匹配的非目标记录少于 16S-SD（396 条和 1,156 条）。对于 COI，是否允许 G–T 配对会改变不同组合的选择性排序。仅凭计算结果无法确定哪种规则最能预测环境样品中的富集效果。引物偏好性还可能影响序列数与生物量的关系（Elbrecht and Leese 2015）。

### 4.2 条形码长度与参考序列取样

COI 长片段仅比短片段多覆盖 14 条记录，但在共同匹配记录中区分出的序列种数超过短片段的两倍。长片段的 247 bp 插入序列与短片段的 106 bp 插入序列仅共享 55 个参考位点（表 2），因此差异同时反映条形码长度和位置的影响。

在 43 条线粒体基因组中，未见插入序列跨标签共享。加入更多登录记录后，即使在 COI 长片段中，也出现了同时标注为 *M. gigas* 和 *M. angulata* 的序列。已有独立研究探讨这两种牡蛎的全基因组分化（Gagnaire et al. 2018）。线粒体读段与两个名称同等匹配时，应保留这种鉴定上的不确定性。

4 条非目标记录的 COI 区段与目标记录完全相同。在这一共享区间内改变引物位置，仍无法将这些序列与对应的目标记录区分开来。关联凭证标本的序列有助于判断问题源于鉴定不确定性，还是标记本身的变异有限。

### 4.3 MiOyster 的区域评估

在区域样品中比较 16S-S 与 16S-SD，可以检验完全匹配率能否预测同一条形码的检出情况。对于 COI，可检验 *C. virginica* 的预测覆盖增幅能否转化为当地样品中的实际检出，以及目标属和 *Talonostrea* 共存时，后者的匹配减少能否在实际样品中重现。备选 COI 组合也值得比较。它丢失的 5 条目标记录中，2 条是可评估但有错配的 *M. gigas* 记录，另 3 条缺少可评估区段。

各标签的取样也不均衡。411 条 *M. gigas* 记录中仅 256 条可用于评估 COI-SD，而 *M. sikamea* 的 716 条记录全部可评估。参考库参与了引物筛选，线粒体基因组参考集也与该库重叠。独立验证仍需使用组成已知的样品。

## 5 结论

MiOyster 的四对引物覆盖三个线粒体区段。按主规则，非简并引物 16S-S 与简并引物 16S-SD 得到相同的插入序列，16S-SD 完全匹配的目标记录更多。COI-SD 贡献了大多数 COI 匹配，COI-LD 则区分出更多序列变体。三个区段均出现了插入序列共享，部分物种鉴定结果因而存在不确定性。

## 数据可用性

随文提供的 [Data S1](Data_S1/) 包含引物目录、逐条记录的匹配结果及插入序列比较。原始参考集和检索程序见 [MiOyster 旧版仓库](https://github.com/GUIBA-EX/MiOyster/tree/336cafcb35938365902aab130ecfc6c20b3ca30a)。MIDORI2 GB275 数据见 [Zenodo](https://doi.org/10.5281/zenodo.25783633)。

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

Gagnaire PA, Lamy JB, Cornette F, Heurtebise S, Dégremont L, Flahauw E, Boudry P, Bierne N, Lapègue S (2018) Analysis of Genome-Wide Differentiation between Native and Introduced Populations of the Cupped Oysters Crassostrea gigas and Crassostrea angulata. Genome Biology and Evolution 10:2518–2534. <https://doi.org/10.1093/gbe/evy194>

Hsiao ST, Chuang SC, Chen KS, Ho PH, Wu CL, Chen CA (2016) DNA barcoding reveals that the common cupped oyster in Taiwan is the Portuguese oyster Crassostrea angulata (Ostreoida; Ostreidae), not C. gigas. Scientific Reports 6:34057. <https://doi.org/10.1038/srep34057>

Katoh K, Standley DM (2013) MAFFT multiple sequence alignment software version 7: improvements in performance and usability. Molecular Biology and Evolution 30:772–780. <https://doi.org/10.1093/molbev/mst010>

Leray M, Knowlton N, Machida RJ (2022) MIDORI2: A collection of quality controlled, preformatted, and regularly updated reference databases for taxonomic assignment of eukaryotic mitochondrial sequences. Environmental DNA 4:894–907. <https://doi.org/10.1002/edn3.303>

Meusnier I, Singer GAC, Landry JF, Hickey DA, Hebert PDN, Hajibabaei M (2008) A universal DNA mini-barcode for biodiversity analysis. BMC Genomics 9:214. <https://doi.org/10.1186/1471-2164-9-214>

Shi X, Jiang Y, Cao L, Zeng C (2024) Development of environmental DNA metabarcoding primers for marine mollusks and comparison with published primers. BMC Ecology and Evolution 24:73. <https://doi.org/10.1186/s12862-024-02265-8>

Untergasser A, Cutcutache I, Koressaar T, Ye J, Faircloth BC, Remm M, Rozen SG (2012) Primer3—new capabilities and interfaces. Nucleic Acids Research 40:e115. <https://doi.org/10.1093/nar/gks596>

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

原有的 `sequences/`、`markers/` 和离线 HTML 报告属于 [v1](https://github.com/GUIBA-EX/MiOyster/tree/v1)。本版序列和结果均见 [Data S1](Data_S1/)。
