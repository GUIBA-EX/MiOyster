# MiOyster · 牡蛎 eDNA 宏条形码的 16S 和 COI 引物

**Fei Xia** · [English](README.md) · [引物 FASTA](sequences/all_testing_primers.fasta) · [引物总表 CSV](sequences/all_testing_primers.csv) · [英文预印本](publications/MiOyster_preprint.pdf) · [非目标扩增](#非目标扩增) · [引物匹配图](#引物匹配图) · [离线工具](#离线查询与复算)

MiOyster 面向广义牡蛎属 *Crassostrea*（含 *Magallana*）的海水环境 DNA 宏条形码调查，提供 6 对单独引物和 1 套混合方案。**所有方案均为计算筛选的候选，尚未经过实验室或野外样品验证。**

## 如何选择

点击方案名查看匹配图。内区长度不含两端引物。核心组包括 41 条印太和 2 条大西洋完整线粒体基因组。表中 **WC2** 包含完全匹配，允许每条引物最多有 2 处错配，并要求每条引物的 3′ 末三位均匹配。

| 方案与匹配图 | 产物 / 内区 (bp) | 印太完全匹配 | 核心完全匹配 | 核心 WC2 |
|:---|---:|---:|---:|---:|
| [16S-S](#mioyster-16s-s) | 162 / 122 | 41/41 | 42/43 | 43/43 |
| [16S-SD](#mioyster-16s-sd) | 162 / 122 | 41/41 | 43/43 | 43/43 |
| [16S-XS](#mioyster-16s-xs) | 139 / 95 | 37/41 | 37/43 | 41/43 |
| [16S-XSD](#mioyster-16s-xsd) | 139 / 95 | 41/41 | 41/43 | 41/43 |
| [COI-SD](#mioyster-coi-sd) | 163 / 119 | 35/41 | 35/43 | 41/43 |
| [COI-LD](#mioyster-coi-ld) | 295 / 253 | 20/41 | 20/43 | 43/43 |
| [COI-SD-Mix](#mioyster-coi-sd-mix) | 160–169 / 119 | 41/41 | 41/43 | 41/43 |

- **印太地区调查**　加入片段和补充组装后，16S-S 完全匹配 211/212 条可评价记录，COI-SD-Mix 完全匹配 1,776/1,882 条。若只使用一对 COI 引物，COI-SD 与混合方案保留相同的 119 bp 内区。
- **兼顾大西洋物种**　只有 16S-SD 完全匹配全部 43 条核心参考。COI-LD 在 WC2 条件下匹配两条大西洋参考，但均未完全匹配。
- **区分近缘种**　在完整线粒体基因组中，*M. gigas* 与 *M. angulata* 的 COI-LD 内区相差 [6–9 个碱基](markers/COI/results/distances.tsv)。纳入片段后，有两种内区序列同时对应这两个物种。遇到这些序列时，应保留两个候选物种。

<details>
<summary>查看覆盖概览图、非目标匹配及判读说明</summary>

![各方案的产物长度及完整线粒体基因组匹配数](figures/MiOyster_overview.svg)

图中末列为其他 45 条牡蛎科完整线粒体参考的 WC2 匹配数。另有 *Talonostrea* 和 DB1 各 1 条，在分标记报告中单列。两个标记均位于线粒体，各自的片段库和可评价记录数不同。片段未覆盖足够的结合位点且未检出匹配时记为未知。仅凭参考序列匹配结果无法确定野外检出率或物种特异性。

[16S 详细结果](16S.zh-CN.md) · [COI 详细结果](markers/COI/README.zh-CN.md) · [跨标记比较数据](results/marker_comparison.csv)

</details>

## 非目标扩增

**16S-S 和 16S-SD 均完全匹配全部 57 条 *Talonostrea* 片段。** 如果调查范围不包括该属，这两对引物存在明显的非目标扩增风险。这 7 套方案的属特异性均未得到实验验证。

主表各单元格显示 **WC2 成对匹配记录数 / 去重后筛查的记录数**。WC2 允许每条引物最多 2 处错配，且 3′ 末三位必须匹配。完整基因组均指线粒体基因组。“其他牡蛎科”不含目标类群、DB1 和单列的 *Talonostrea*。部分片段缺少结合位点，表中比例不能作为实验扩增率。

| 方案 | 其他牡蛎科完整基因组 | 其他牡蛎科片段 | *Talonostrea* 完整基因组 | *Talonostrea* 片段 | 牡蛎科外完整基因组 |
| :--- | ---: | ---: | ---: | ---: | ---: |
| [16S-S](#mioyster-16s-s) | 1/45 | 1/1041 | 1/1 | 57/57 | 0/436 |
| [16S-SD](#mioyster-16s-sd) | 1/45 | 1/1041 | 1/1 | 57/57 | 0/436 |
| [16S-XS](#mioyster-16s-xs) | 1/45 | 1/1041 | 0/1 | 0/57 | 0/436 |
| [16S-XSD](#mioyster-16s-xsd) | 1/45 | 1/1041 | 0/1 | 0/57 | 0/436 |
| [COI-SD](#mioyster-coi-sd) | 1/45 | 3/1766 | 0/1 | 1/100 | 0/436 |
| [COI-LD](#mioyster-coi-ld) | 2/45 | 3/1766 | 1/1 | 44/100 | 0/436 |
| [COI-SD-Mix](#mioyster-coi-sd-mix) | 1/45 | 3/1766 | 0/1 | 1/100 | 0/436 |

在 436 条牡蛎科外完整参考中，7 套方案均无 WC2 命中。但在另一组科外片段中，16S-S 和 16S-SD 均命中了 *Neopycnodonte cochlear*（JF496758.1）。7 套方案还都命中了标注为 *Alectryonella plicatula* 的 NC_056354.1。该记录的 COI 与 *M. gigas* KJ855241.1 完全一致，物种标注需复核。

<details>
<summary>放宽错配规则后，各方案的命中数如何变化</summary>

GT2 允许 G–T 配对，包括 3′ 末端。WC2 Free 取消末三位匹配要求，仍限制每条引物最多 2 处错配。去掉末端限制后，16S-SD 对其他牡蛎科完整线粒体基因组的命中数从 1/45 增至 45/45。

| 方案 | 其他牡蛎科片段（GT2） | *Talonostrea* 片段（GT2） | 其他牡蛎科完整基因组（WC2 Free） |
| :--- | ---: | ---: | ---: |
| 16S-S | 106/1041 | 57/57 | 13/45 |
| 16S-SD | 106/1041 | 57/57 | 45/45 |
| 16S-XS | 1/1041 | 47/57 | 1/45 |
| 16S-XSD | 1/1041 | 56/57 | 1/45 |
| COI-SD | 5/1766 | 2/100 | 1/45 |
| COI-LD | 3/1766 | 45/100 | 2/45 |
| COI-SD-Mix | 44/1766 | 9/100 | 1/45 |

</details>

<details>
<summary>COI SD-Mix 全部 25 种配对的 WC2 结果</summary>

点击配对名称查看逐碱基匹配图。同一参考可能被多种配对命中，混合组汇总时只计一次，因此不能将各行命中数相加。

| 配对 | 其他牡蛎科完整基因组 | 其他牡蛎科片段 | *Talonostrea* 完整基因组 | *Talonostrea* 片段 | 牡蛎科外完整基因组 |
| :--- | ---: | ---: | ---: | ---: | ---: |
| [F1 × R1](publications/matching/08_mix11.png) | 0/45 | 0/1766 | 0/1 | 0/100 | 0/436 |
| [F1 × R2](publications/matching/09_mix12.png) | 0/45 | 0/1766 | 0/1 | 0/100 | 0/436 |
| [F1 × R3](publications/matching/10_mix13.png) | 0/45 | 0/1766 | 0/1 | 0/100 | 0/436 |
| [F1 × R4](publications/matching/11_mix14.png) | 0/45 | 0/1766 | 0/1 | 0/100 | 0/436 |
| [F1 × R5](publications/matching/12_mix15.png) | 0/45 | 0/1766 | 0/1 | 0/100 | 0/436 |
| [F2 × R1](publications/matching/13_mix21.png) | 1/45 | 2/1766 | 0/1 | 1/100 | 0/436 |
| [F2 × R2](publications/matching/14_mix22.png) | 1/45 | 2/1766 | 0/1 | 1/100 | 0/436 |
| [F2 × R3](publications/matching/15_mix23.png) | 1/45 | 2/1766 | 0/1 | 1/100 | 0/436 |
| [F2 × R4](publications/matching/16_mix24.png) | 1/45 | 2/1766 | 0/1 | 1/100 | 0/436 |
| [F2 × R5](publications/matching/17_mix25.png) | 0/45 | 0/1766 | 0/1 | 0/100 | 0/436 |
| [F3 × R1](publications/matching/18_mix31.png) | 1/45 | 3/1766 | 0/1 | 1/100 | 0/436 |
| [F3 × R2](publications/matching/19_mix32.png) | 1/45 | 3/1766 | 0/1 | 1/100 | 0/436 |
| [F3 × R3](publications/matching/20_mix33.png) | 1/45 | 2/1766 | 0/1 | 1/100 | 0/436 |
| [F3 × R4](publications/matching/21_mix34.png) | 1/45 | 3/1766 | 0/1 | 1/100 | 0/436 |
| [F3 × R5](publications/matching/22_mix35.png) | 0/45 | 1/1766 | 0/1 | 0/100 | 0/436 |
| [F4 × R1](publications/matching/23_mix41.png) | 0/45 | 0/1766 | 0/1 | 0/100 | 0/436 |
| [F4 × R2](publications/matching/24_mix42.png) | 0/45 | 0/1766 | 0/1 | 0/100 | 0/436 |
| [F4 × R3](publications/matching/25_mix43.png) | 0/45 | 0/1766 | 0/1 | 0/100 | 0/436 |
| [F4 × R4](publications/matching/26_mix44.png) | 0/45 | 0/1766 | 0/1 | 0/100 | 0/436 |
| [F4 × R5](publications/matching/27_mix45.png) | 0/45 | 0/1766 | 0/1 | 0/100 | 0/436 |
| [F5 × R1](publications/matching/28_mix51.png) | 0/45 | 1/1766 | 0/1 | 0/100 | 0/436 |
| [F5 × R2](publications/matching/29_mix52.png) | 0/45 | 1/1766 | 0/1 | 0/100 | 0/436 |
| [F5 × R3](publications/matching/30_mix53.png) | 0/45 | 0/1766 | 0/1 | 0/100 | 0/436 |
| [F5 × R4](publications/matching/31_mix54.png) | 0/45 | 1/1766 | 0/1 | 0/100 | 0/436 |
| [F5 × R5](publications/matching/32_mix55.png) | 0/45 | 1/1766 | 0/1 | 0/100 | 0/436 |

</details>

[16S 统计](results/comparison.tsv) · [COI 统计](markers/COI/results/comparison.tsv) · [各组分配对结果](markers/COI/results/assay_comparison.tsv) · [补充表 S5](publications/tables/TableS5.tsv)

## 引物清单

[7 套方案](sequences/primer_sets.csv)共使用 22 个引物编号，按序列[去重后为 20 条](sequences/unique_oligos.csv)。序列均按 5′ 到 3′ 方向书写，不含接头。XS、S 和 L 分别表示超短、短和长片段，D 表示简并设计，`_F` 和 `_R` 分别表示正向和反向。

| 标记 | 配对与组分 | 序列 |
|---|---|---|
| 16S | [4 对引物](sequences/primer_pairs.csv) | [FASTA](sequences/primers.fasta) |
| COI | [2 对引物](markers/COI/sequences/primer_pairs.csv) | [FASTA](markers/COI/sequences/primers.fasta) |
| COI SD-Mix | [5 条正向和 5 条反向组分](markers/COI/sequences/pool.tsv) | [27 条不同的变体](sequences/COI_SD-Mix_variants.csv) |

混合组的 10 条组分展开后得到 27 条不同的序列，其中 R1 和 R2 共用 1 条变体。25 种配对中只要有一种匹配，该记录就计入一次。计算未模拟扩增竞争或丰度。[新旧编号对照](sequences/id_map.csv)

## 预印本与补充材料

*MiOyster: in silico evaluation of 16S and COI primers for cupped oyster eDNA metabarcoding* · Fei Xia · 英文预印本，未经同行评审

- **正文** · [PDF](publications/MiOyster_preprint.pdf) · [Word](publications/MiOyster_preprint.docx)
- **补充材料** · [PDF](publications/Supplementary.pdf) · [Word](publications/Supplementary.docx) · [图表与源文件](publications/README.md)

## 离线查询与复算

下载 [report.html](report.html) 并在本地浏览器打开，可切换标记、导出序列和查询已去除引物的 ASV。数据目录和复算流程见[项目文件说明](PROJECT_FILES.md)。

<details>
<summary>批量查询、文件校验与重新计算</summary>

安装 Biopython 后，从仓库根目录运行以下示例。将最后一个参数替换为自己的去引物 FASTA 文件即可批量查询。

```sh
python3 scripts/lookup.py MiOyster-16S-S sequences/MiOyster-16S-S_inserts.fasta
python3 scripts/lookup.py MiOyster-COI-SD-Mix markers/COI/sequences/MiOyster-COI-SD-Mix_inserts.fasta
```

运行 `python3 scripts/verify.py` 校验本地文件。复算需准备 Python 3.10–3.12、C++17 编译器、gzip 和 [Python 依赖](requirements.txt)。运行 `sh scripts/rebuild.sh` 可从冻结输入重新生成两套标记结果及合并清单。**该命令会覆盖衍生文件。**

[16S 方法](docs/METHODS.md) · [COI 方法](markers/COI/docs/METHODS.md)

</details>

## 引物匹配图

[32 张匹配图合集 PDF](publications/Matching_atlas.pdf) · [单图 PDF 和 PNG](publications/matching/README.md) · [返回方案对照表](#如何选择)

逐碱基比对图每行对应一条代表性参考序列。正反向结合位点均按引物的 5′ 到 3′ 方向展示。橙色标记错配，红色标记方框内 3′ 末三位的错配。**NA** 表示无法完整展示该位点的比对。图中完全匹配单独标为 **Exact**，**WC2** 仅标记符合规则但有错配的记录。点击图片可查看原尺寸 PNG。

[16S](#mioyster-16s-s) · [COI](#mioyster-coi-sd) · [COI SD-Mix](#mioyster-coi-sd-mix)

### MiOyster-16S-S

[![MiOyster-16S-S](publications/matching/01_MiOyster-16S-S.png)](publications/matching/01_MiOyster-16S-S.png)

[PDF](publications/matching/01_MiOyster-16S-S.pdf) · [返回方案对照表](#如何选择)

### MiOyster-16S-SD

[![MiOyster-16S-SD](publications/matching/02_MiOyster-16S-SD.png)](publications/matching/02_MiOyster-16S-SD.png)

[PDF](publications/matching/02_MiOyster-16S-SD.pdf) · [返回方案对照表](#如何选择)

### MiOyster-16S-XS

[![MiOyster-16S-XS](publications/matching/03_MiOyster-16S-XS.png)](publications/matching/03_MiOyster-16S-XS.png)

[PDF](publications/matching/03_MiOyster-16S-XS.pdf) · [返回方案对照表](#如何选择)

### MiOyster-16S-XSD

[![MiOyster-16S-XSD](publications/matching/04_MiOyster-16S-XSD.png)](publications/matching/04_MiOyster-16S-XSD.png)

[PDF](publications/matching/04_MiOyster-16S-XSD.pdf) · [返回方案对照表](#如何选择)

### MiOyster-COI-SD

[![MiOyster-COI-SD](publications/matching/05_MiOyster-COI-SD.png)](publications/matching/05_MiOyster-COI-SD.png)

[PDF](publications/matching/05_MiOyster-COI-SD.pdf) · [返回方案对照表](#如何选择)

### MiOyster-COI-LD

[![MiOyster-COI-LD](publications/matching/06_MiOyster-COI-LD.png)](publications/matching/06_MiOyster-COI-LD.png)

[PDF](publications/matching/06_MiOyster-COI-LD.pdf) · [返回方案对照表](#如何选择)

### MiOyster-COI-SD-Mix

矩阵每列对应一种配对，最后一列汇总各参考序列的最佳匹配结果。展开矩阵下方的正向引物分组，即可查看它与 5 条反向引物的逐碱基比对。

[![MiOyster-COI-SD-Mix](publications/matching/07_MiOyster-COI-SD-Mix.png)](publications/matching/07_MiOyster-COI-SD-Mix.png)

[PDF](publications/matching/07_MiOyster-COI-SD-Mix.pdf) · [返回方案对照表](#如何选择)

<details>
<summary><strong>F1 × R1–R5</strong> · 5 张匹配图</summary>

**F1 × R1** · [PDF](publications/matching/08_mix11.pdf)

[![MiOyster-COI-SD-Mix F1 × R1](publications/matching/08_mix11.png)](publications/matching/08_mix11.png)

**F1 × R2** · [PDF](publications/matching/09_mix12.pdf)

[![MiOyster-COI-SD-Mix F1 × R2](publications/matching/09_mix12.png)](publications/matching/09_mix12.png)

**F1 × R3** · [PDF](publications/matching/10_mix13.pdf)

[![MiOyster-COI-SD-Mix F1 × R3](publications/matching/10_mix13.png)](publications/matching/10_mix13.png)

**F1 × R4** · [PDF](publications/matching/11_mix14.pdf)

[![MiOyster-COI-SD-Mix F1 × R4](publications/matching/11_mix14.png)](publications/matching/11_mix14.png)

**F1 × R5** · [PDF](publications/matching/12_mix15.pdf)

[![MiOyster-COI-SD-Mix F1 × R5](publications/matching/12_mix15.png)](publications/matching/12_mix15.png)

</details>

<details>
<summary><strong>F2 × R1–R5</strong> · 5 张匹配图</summary>

**F2 × R1** · [PDF](publications/matching/13_mix21.pdf)

[![MiOyster-COI-SD-Mix F2 × R1](publications/matching/13_mix21.png)](publications/matching/13_mix21.png)

**F2 × R2** · [PDF](publications/matching/14_mix22.pdf)

[![MiOyster-COI-SD-Mix F2 × R2](publications/matching/14_mix22.png)](publications/matching/14_mix22.png)

**F2 × R3** · [PDF](publications/matching/15_mix23.pdf)

[![MiOyster-COI-SD-Mix F2 × R3](publications/matching/15_mix23.png)](publications/matching/15_mix23.png)

**F2 × R4** · [PDF](publications/matching/16_mix24.pdf)

[![MiOyster-COI-SD-Mix F2 × R4](publications/matching/16_mix24.png)](publications/matching/16_mix24.png)

**F2 × R5** · [PDF](publications/matching/17_mix25.pdf)

[![MiOyster-COI-SD-Mix F2 × R5](publications/matching/17_mix25.png)](publications/matching/17_mix25.png)

</details>

<details>
<summary><strong>F3 × R1–R5</strong> · 5 张匹配图</summary>

**F3 × R1** · [PDF](publications/matching/18_mix31.pdf)

[![MiOyster-COI-SD-Mix F3 × R1](publications/matching/18_mix31.png)](publications/matching/18_mix31.png)

**F3 × R2** · [PDF](publications/matching/19_mix32.pdf)

[![MiOyster-COI-SD-Mix F3 × R2](publications/matching/19_mix32.png)](publications/matching/19_mix32.png)

**F3 × R3** · [PDF](publications/matching/20_mix33.pdf)

[![MiOyster-COI-SD-Mix F3 × R3](publications/matching/20_mix33.png)](publications/matching/20_mix33.png)

**F3 × R4** · [PDF](publications/matching/21_mix34.pdf)

[![MiOyster-COI-SD-Mix F3 × R4](publications/matching/21_mix34.png)](publications/matching/21_mix34.png)

**F3 × R5** · [PDF](publications/matching/22_mix35.pdf)

[![MiOyster-COI-SD-Mix F3 × R5](publications/matching/22_mix35.png)](publications/matching/22_mix35.png)

</details>

<details>
<summary><strong>F4 × R1–R5</strong> · 5 张匹配图</summary>

**F4 × R1** · [PDF](publications/matching/23_mix41.pdf)

[![MiOyster-COI-SD-Mix F4 × R1](publications/matching/23_mix41.png)](publications/matching/23_mix41.png)

**F4 × R2** · [PDF](publications/matching/24_mix42.pdf)

[![MiOyster-COI-SD-Mix F4 × R2](publications/matching/24_mix42.png)](publications/matching/24_mix42.png)

**F4 × R3** · [PDF](publications/matching/25_mix43.pdf)

[![MiOyster-COI-SD-Mix F4 × R3](publications/matching/25_mix43.png)](publications/matching/25_mix43.png)

**F4 × R4** · [PDF](publications/matching/26_mix44.pdf)

[![MiOyster-COI-SD-Mix F4 × R4](publications/matching/26_mix44.png)](publications/matching/26_mix44.png)

**F4 × R5** · [PDF](publications/matching/27_mix45.pdf)

[![MiOyster-COI-SD-Mix F4 × R5](publications/matching/27_mix45.png)](publications/matching/27_mix45.png)

</details>

<details>
<summary><strong>F5 × R1–R5</strong> · 5 张匹配图</summary>

**F5 × R1** · [PDF](publications/matching/28_mix51.pdf)

[![MiOyster-COI-SD-Mix F5 × R1](publications/matching/28_mix51.png)](publications/matching/28_mix51.png)

**F5 × R2** · [PDF](publications/matching/29_mix52.pdf)

[![MiOyster-COI-SD-Mix F5 × R2](publications/matching/29_mix52.png)](publications/matching/29_mix52.png)

**F5 × R3** · [PDF](publications/matching/30_mix53.pdf)

[![MiOyster-COI-SD-Mix F5 × R3](publications/matching/30_mix53.png)](publications/matching/30_mix53.png)

**F5 × R4** · [PDF](publications/matching/31_mix54.pdf)

[![MiOyster-COI-SD-Mix F5 × R4](publications/matching/31_mix54.png)](publications/matching/31_mix54.png)

**F5 × R5** · [PDF](publications/matching/32_mix55.pdf)

[![MiOyster-COI-SD-Mix F5 × R5](publications/matching/32_mix55.png)](publications/matching/32_mix55.png)

</details>

[返回方案对照表](#如何选择)
