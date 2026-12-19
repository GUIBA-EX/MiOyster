# MiOyster · 广义牡蛎属海水 eDNA 的 16S 和 COI 引物

**Fei Xia** · [English](README.md) · [离线报告](report.html) · [全部引物 FASTA](sequences/all_testing_primers.fasta) · [引物总表 CSV](sequences/all_testing_primers.csv) · [文件与复算](PROJECT_FILES.md)

[英文预印本](publications/README.md) · [正文 PDF](publications/MiOyster_preprint.pdf) · [可编辑 Word](publications/MiOyster_preprint.docx) · [补充材料](publications/Supplementary.pdf) · [32 张匹配图合集](publications/Matching_atlas.pdf) · [逐对查看](publications/matching/README.md)

**[引物匹配图](#引物匹配图)** · [16S-S](#mioyster-16s-s) · [16S-SD](#mioyster-16s-sd) · [16S-XS](#mioyster-16s-xs) · [16S-XSD](#mioyster-16s-xsd) · [COI-SD](#mioyster-coi-sd) · [COI-LD](#mioyster-coi-ld) · [COI-SD-Mix](#mioyster-coi-sd-mix)

MiOyster 面向广义 *Crassostrea*（含 *Magallana*）的海水环境 DNA 宏条形码调查，收录 6 对单独引物和 1 套混合方案。两个线粒体标记共用一组完整线粒体参考，另有各自的片段库。**全部方案均为计算候选，尚未进行湿实验及野外样品验证。**

![引物产物长度和完整参考匹配](figures/MiOyster_overview.svg)

## 如何选择

- **印太调查。** 16S-S 和 COI-SD-Mix 均完全匹配 41 条印太完整参考。加入片段和补充组装后，分别为 211/212 和 1,776/1,882 条可评价序列。只需一对 COI 引物时，SD 与 SD-Mix 保留同一段 119 bp 内区。
- **跨洋调查。** 16S-SD 完全匹配全部 43 条核心完整参考。COI-LD 完全匹配 20/43，允许每端最多 2 个替换并要求 3′ 末三位兼容时为 43/43。大西洋核心两种均缺少 COI-LD 的完全匹配记录。
- **近缘种判读。** 在同批完整线粒体上，*M. gigas* 与 *M. angulata* 的 COI-LD 内区相差 6–9 个碱基。加入片段后，仍有 2 种内区同时带这两个标签。共享条码请保留多个候选。16S 与 COI 均位于线粒体，不能视为两份独立的核遗传证据。

[16S 详细结果](16S.zh-CN.md) · [COI 详细结果](markers/COI/README.zh-CN.md) · [跨标记汇总](results/marker_comparison.csv) · [同一登录号的配对距离](markers/COI/results/distances.tsv)

## 引物清单

[7 套方案](sequences/primer_sets.csv) 共 22 个引物编号，按碱基序列[去重后为 20 条](sequences/unique_oligos.csv)。XS、S、L 分别指超短、短和长片段，D 表示简并方案，方向以 `_F`、`_R` 区分。所有序列均按 5′→3′ 给出，不含接头。[新旧编号对照](sequences/id_map.csv)

|标记|方案|总长 / 内区 bp|清单|
|---|---|---:|---|
|16S|XS、XSD|139 / 95|[配对表](sequences/primer_pairs.csv)|
|16S|S、SD|162 / 122|[引物 FASTA](sequences/primers.fasta)|
|COI|SD|163 / 119|[配对表](markers/COI/sequences/primer_pairs.csv)|
|COI|SD-Mix|160–169 / 119|[5 条前向与 5 条反向组分](markers/COI/sequences/pool.tsv)|
|COI|LD|295 / 253|[引物 FASTA](markers/COI/sequences/primers.fasta)|

[SD-Mix 的 27 条独立变体](sequences/COI_SD-Mix_variants.csv)由总表的 10 个组分展开得到，R1 和 R2 共用一个变体。两份清单不重复计入。命中取 25 种配对的并集，未模拟扩增竞争或丰度。

## 如何读图

上图前两列依次为印太 41 条和跨洋核心 43 条完整参考的完全匹配数。末列是其他牡蛎科 45 条完整参考的 WC2 命中数。另有 *Talonostrea* 和 DB1 各 1 条，单列在标记报告中。片段缺失窗口且无匹配时记为未知。两个标记的片段分母不同，参考匹配率不能解释为海水实测检出率。

## 离线查询与复算

下载并在本地打开 [report.html](report.html)，可切换两个标记、导出表格并查询去引物的 ASV。安装 Biopython 后可从仓库根目录运行以下示例，最后一个参数可换成自己的去引物 FASTA。

```sh
python3 scripts/lookup.py MiOyster-16S-S sequences/MiOyster-16S-S_inserts.fasta
python3 scripts/lookup.py MiOyster-COI-SD-Mix markers/COI/sequences/MiOyster-COI-SD-Mix_inserts.fasta
```

运行 `python3 scripts/verify.py` 做离线一致性检查。准备 Python 3.10–3.12、C++17 编译器、gzip 和 [Python 依赖](requirements.txt) 后，运行 `sh scripts/rebuild.sh` 可从冻结输入重新生成两个标记和总表，覆盖衍生文件。详见[复算说明](PROJECT_FILES.md)、[16S 方法](docs/METHODS.md)与 [COI 方法](markers/COI/docs/METHODS.md)。


## 引物匹配图

每行尽量选取一条代表性参考序列。正反向结合位点均按引物的 5′ 到 3′ 方向展示。橙色标出错配，红色标出方框内 3′ 末三位的错配。NA 表示无法完整展示该位点的比对。点击图片可查看原尺寸 PNG。

[16S-S](#mioyster-16s-s) · [16S-SD](#mioyster-16s-sd) · [16S-XS](#mioyster-16s-xs) · [16S-XSD](#mioyster-16s-xsd) · [COI-SD](#mioyster-coi-sd) · [COI-LD](#mioyster-coi-ld) · [COI-SD-Mix](#mioyster-coi-sd-mix)

### MiOyster-16S-S

[![MiOyster-16S-S](publications/matching/01_MiOyster-16S-S.png)](publications/matching/01_MiOyster-16S-S.png)

### MiOyster-16S-SD

[![MiOyster-16S-SD](publications/matching/02_MiOyster-16S-SD.png)](publications/matching/02_MiOyster-16S-SD.png)

### MiOyster-16S-XS

[![MiOyster-16S-XS](publications/matching/03_MiOyster-16S-XS.png)](publications/matching/03_MiOyster-16S-XS.png)

### MiOyster-16S-XSD

[![MiOyster-16S-XSD](publications/matching/04_MiOyster-16S-XSD.png)](publications/matching/04_MiOyster-16S-XSD.png)

### MiOyster-COI-SD

[![MiOyster-COI-SD](publications/matching/05_MiOyster-COI-SD.png)](publications/matching/05_MiOyster-COI-SD.png)

### MiOyster-COI-LD

[![MiOyster-COI-LD](publications/matching/06_MiOyster-COI-LD.png)](publications/matching/06_MiOyster-COI-LD.png)

### MiOyster-COI-SD-Mix

矩阵每列对应一种配对，最后一列汇总各参考序列的最佳匹配结果。展开矩阵下方的正向引物分组，即可查看它与 5 条反向引物的逐碱基比对。

[![MiOyster-COI-SD-Mix](publications/matching/07_MiOyster-COI-SD-Mix.png)](publications/matching/07_MiOyster-COI-SD-Mix.png)

<details>
<summary><strong>F1 × R1–R5</strong> · 5 张匹配图</summary>

**F1 × R1**

[![MiOyster-COI-SD-Mix F1 × R1](publications/matching/08_mix11.png)](publications/matching/08_mix11.png)

**F1 × R2**

[![MiOyster-COI-SD-Mix F1 × R2](publications/matching/09_mix12.png)](publications/matching/09_mix12.png)

**F1 × R3**

[![MiOyster-COI-SD-Mix F1 × R3](publications/matching/10_mix13.png)](publications/matching/10_mix13.png)

**F1 × R4**

[![MiOyster-COI-SD-Mix F1 × R4](publications/matching/11_mix14.png)](publications/matching/11_mix14.png)

**F1 × R5**

[![MiOyster-COI-SD-Mix F1 × R5](publications/matching/12_mix15.png)](publications/matching/12_mix15.png)

</details>

<details>
<summary><strong>F2 × R1–R5</strong> · 5 张匹配图</summary>

**F2 × R1**

[![MiOyster-COI-SD-Mix F2 × R1](publications/matching/13_mix21.png)](publications/matching/13_mix21.png)

**F2 × R2**

[![MiOyster-COI-SD-Mix F2 × R2](publications/matching/14_mix22.png)](publications/matching/14_mix22.png)

**F2 × R3**

[![MiOyster-COI-SD-Mix F2 × R3](publications/matching/15_mix23.png)](publications/matching/15_mix23.png)

**F2 × R4**

[![MiOyster-COI-SD-Mix F2 × R4](publications/matching/16_mix24.png)](publications/matching/16_mix24.png)

**F2 × R5**

[![MiOyster-COI-SD-Mix F2 × R5](publications/matching/17_mix25.png)](publications/matching/17_mix25.png)

</details>

<details>
<summary><strong>F3 × R1–R5</strong> · 5 张匹配图</summary>

**F3 × R1**

[![MiOyster-COI-SD-Mix F3 × R1](publications/matching/18_mix31.png)](publications/matching/18_mix31.png)

**F3 × R2**

[![MiOyster-COI-SD-Mix F3 × R2](publications/matching/19_mix32.png)](publications/matching/19_mix32.png)

**F3 × R3**

[![MiOyster-COI-SD-Mix F3 × R3](publications/matching/20_mix33.png)](publications/matching/20_mix33.png)

**F3 × R4**

[![MiOyster-COI-SD-Mix F3 × R4](publications/matching/21_mix34.png)](publications/matching/21_mix34.png)

**F3 × R5**

[![MiOyster-COI-SD-Mix F3 × R5](publications/matching/22_mix35.png)](publications/matching/22_mix35.png)

</details>

<details>
<summary><strong>F4 × R1–R5</strong> · 5 张匹配图</summary>

**F4 × R1**

[![MiOyster-COI-SD-Mix F4 × R1](publications/matching/23_mix41.png)](publications/matching/23_mix41.png)

**F4 × R2**

[![MiOyster-COI-SD-Mix F4 × R2](publications/matching/24_mix42.png)](publications/matching/24_mix42.png)

**F4 × R3**

[![MiOyster-COI-SD-Mix F4 × R3](publications/matching/25_mix43.png)](publications/matching/25_mix43.png)

**F4 × R4**

[![MiOyster-COI-SD-Mix F4 × R4](publications/matching/26_mix44.png)](publications/matching/26_mix44.png)

**F4 × R5**

[![MiOyster-COI-SD-Mix F4 × R5](publications/matching/27_mix45.png)](publications/matching/27_mix45.png)

</details>

<details>
<summary><strong>F5 × R1–R5</strong> · 5 张匹配图</summary>

**F5 × R1**

[![MiOyster-COI-SD-Mix F5 × R1](publications/matching/28_mix51.png)](publications/matching/28_mix51.png)

**F5 × R2**

[![MiOyster-COI-SD-Mix F5 × R2](publications/matching/29_mix52.png)](publications/matching/29_mix52.png)

**F5 × R3**

[![MiOyster-COI-SD-Mix F5 × R3](publications/matching/30_mix53.png)](publications/matching/30_mix53.png)

**F5 × R4**

[![MiOyster-COI-SD-Mix F5 × R4](publications/matching/31_mix54.png)](publications/matching/31_mix54.png)

**F5 × R5**

[![MiOyster-COI-SD-Mix F5 × R5](publications/matching/32_mix55.png)](publications/matching/32_mix55.png)

</details>
