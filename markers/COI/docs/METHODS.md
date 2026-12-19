# MiOyster COI ｜ 数据来源、计算方法与复核

2026-12-19。按 MiOyster 16S 的目标分组扩展 COI。参考 [edna_primer_designer](https://github.com/GUIBA-EX/edna_primer_designer) 的证据分层、[MiCucumber](https://github.com/GUIBA-EX/MiCucumber) 的海洋背景和错配模型、[MiLily](https://github.com/GUIBA-EX/MiLily) 与 [MiScle](https://github.com/GUIBA-EX/MiScle) 的变体检查与结果组织。MiOyster-COI-SD、LD 和 SD-Mix 是本次工作的候选名称。

## 1　冻结参考

- [NCBI Nucleotide](https://www.ncbi.nlm.nih.gov/nuccore/) 的检索时间、检索式和 accession.version 保存在 [data/raw](../data/raw/) 的 JSON 中。按 ESearch 返回的清单核对 EFetch 的 GenBank 分片。Ostreidae 标题检索 7,104 条，Pinctada 标题检索 308 条，区域及辅助核查 8 条。标题和长度筛选会漏掉未按这些方式注释的材料。各路取并集，不把原始检索数相加当作样本量。
- 继承 MiOyster 16S 的线粒体整条参考、原始名称、分析分组和拓扑。冻结数据为 [mt.tsv.gz](../data/mt.tsv.gz)、[mt_metadata.tsv](../data/mt_metadata.tsv) 和 [COI_anchors.fa](../data/COI_anchors.fa)。从 90 个去重牡蛎科完整参考的 CDS 注释提取 COI，按注释拼接跨起点的 PV711311.1、PV711312.1 和 NC_022688.1。*M. gigas* [KJ855241.1](https://www.ncbi.nlm.nih.gov/nuccore/KJ855241.1) 的 1–1,617 为完整 COI。NC_001276.1 所注释的 COI 在比对中少了 5′ 端 99 nt，因此采用前者计数。SD 和 LD 在 NC_001276.1 实际扫描区间分别为 15,832–15,994、15,674–15,968。本文坐标从 1 起算，含两端。原始 FASTA 标头保留 Biopython 的 0 起算、右开区间。
- [MiCucumber 快照](https://github.com/GUIBA-EX/MiCucumber/tree/2bee6b5b20372d04916a5d92e8def025b14ec9d4) 的 results/external_panel/COI_background.fasta 对应 127 条，markers/12S_COI/COI/background.fasta 对应 2,216 条。标签与序列见 [background.tsv.gz](../data/background.tsv.gz)，同号记录优先保留新面板，另新增 2,337 条背景。该面板是辅助对照，不能代表海水中的全部生物。
- [manifest.tsv](../data/manifest.tsv) 保留 10,310 个不同登录号。AY247336.1 仅有 16S，故实际扫描 10,309 条。分层内按分析标签和整条序列 SHA-256 去重，优先 NC_，再按登录号排序。不同起点的环状序列未旋转归一化。参考片段长短不同，可能来自同一个体。统计口径是去重序列，无法据此计算独立样本的检出率或置信区间。

|层|原始登录号|去重代表|用途|
|---|---:|---:|---|
|complete|114|90|印太 41、大西洋 2、其他牡蛎科 45、DB1 与 Talonostrea 各 1|
|assembly|10|10|另列的线粒体组装或长片段|
|fragment|7,045|4,271|牡蛎科，要求线粒体来源及 COI CDS 注释|
|external_complete|436|436|其他双壳类、珍珠贝和海洋类群|
|external_fragment|289|215|珍珠贝 COI 片段|
|MiCucumber|2,337|2,337|已有背景|
|audit|78|73|隔离记录，仅扫描，不进主统计或内区库|

片段检查 COI CDS、来源、UNVERIFIED 标识和按无脊椎动物线粒体遗传密码表 5 翻译的内部终止。隔离记录中 69 条缺所需注释或线粒体来源，4 条为 UNVERIFIED，5 条有 gigas 与 angulata 名称冲突，分别为 AJ553907.1、AJ553908.1、AY397685.1、AY397686.1、AY455664.1。没有仅因未命中引物而删除的记录。

将 *C. madrasensis*、*C. iredalei* 归入 *M. bilineata*，*C. brasiliana* 归入 *C. tulipa*。保留原名和凭证，分组不构成对物种有效性的判定。大西洋核心包括 *C. tulipa* 与 *C. virginica*。扩展组包括 *C. corteziensis*、*C. rhizophorae*、*M. gryphoides* 和本次无可用 COI 记录的 *C. mangle*。NC_018763.1 按原名归到 DB1，未替代 *M. dianbaiensis*。该种有 [AB971935.1](https://www.ncbi.nlm.nih.gov/nuccore/AB971935.1) 等片段支持。其 EMB07 的 16S 为 AB971994.1。沿用 [Zhou 等的广东记录](https://doi.org/10.3389/fmars.2025.1602823)进行区域对照，本次取 COI 的 PQ452111.1、PQ455391.1、PQ455392.1。

## 2　序列窗口与候选筛选

1. 对完整 COI 用 MAFFT 7.526 比对。以 KJ855241.1 前 810 nt 的非空列作投影。其余牡蛎科片段、补充组装用 Biopython 双方向局部比对，匹配 +2，替换 −2，开缺口 −9，延伸 −2，选择分数更高的方向。按非空列计算与参考的一致度，阈值为 0.66。投影省略相对参考的插入，用于初筛及判断窗口可评价性。正式命中在原始序列上重新扫描。
2. 按 15 个具备 COI 的目标标签提取多数序列。以每个物种的表现和最低覆盖为主要指标，避免单个物种的记录量主导评分。初筛 18–24 nt，简并度每端不超过 8，末位无简并，末三位含固定 G 或 C，排除可生成 5 个连续相同碱基的序列。共保留 15,022 行单端候选。起始搜索的简并及长度条件仅用于产生第一批候选。
3. 初筛按每个具体变体 Tm 53–68 °C、正反向最大差 6 °C、总长 125–310 bp 等条件，使用物种等权覆盖、最差物种、完全匹配、背景和简并度排序。通过基本条件的 61,837 个配对分为 ≤210 bp 和较长窗口，按区域、跨洋及偏重完全匹配的目标分别排序。精确规则见 [design.py](../scripts/design.py) 与 [pairs.py](../scripts/pairs.py)。[ranked.tsv](../results/ranked.tsv) 的背景、最低覆盖和完全匹配属于投影初筛值，部分方案可进入多个排序。
4. 选取 91 个不同配对作全库扫描。根据反复出现的结合位点变体，另评估 48 个调整条目，其中 refine010 复用 trial064 作对照。加入 SD-Mix 的 25 种组合与 4 对公开引物，共 168 个条目、167 对不同序列。调整阶段放宽初筛简并和温差限制，所有变体重新测算。SD 选用 refine006，在 163 bp 窗口兼顾印太覆盖和较少的背景命中，但其简并度及变体 Tm 跨度偏大。LD 为 trial002，保留跨洋 WC2 和较长内区，较 trial001 的最大温差小，仍有明显错配和 Talonostrea 风险。选择包含人工权衡，未对所有可能寡核苷酸穷举。
5. SD-Mix 根据印太常见结合区与少数目标的特有变体，保持和 SD 相同的 3′ 端位置，调节 5′ 端长度。25 种配对按任一阳性判为命中，同一条参考不重复累加。共用 119 bp 内区，1 个 R 变体重复。热力学按去重后的 11 F 和 16 R 评估。SD-Mix 的总配对命中不能解释为混合模板的产物比例或均一性。所有结果均为设计集内筛查。

## 3　独立扫描与分母

[scan.cpp](../scripts/scan.cpp) 在原始序列的正反方向扫描。环状记录允许跨起点，长度为 70–450 bp 且不超过原记录长度，整段需为 A/C/G/T。只允许碱基替换。引物按 IUPAC 集合匹配，反向引物按合成方向记录。exact 要求双端完全匹配，WC1 与 WC2 分别允许每端最多 1 或 2 个替换，均要求 3′ 末三位兼容。GT2 另外允许 G–T 配对。带 free 后缀的模型取消末端限制。结果保留 WC3 自由末端与 GT2 自由末端的并集，其余模型为子集。原始表见 [products.tsv.gz](../results/products.tsv.gz)。

[独立核查](../results/crosscheck.json) 使用 Python 分块正则匹配，重建所有 WC2 和完全匹配产物，核对方案、登录号、方向、坐标、长度、内区序列和完全匹配状态。共 402,763 条 WC2 产物，其中 187,049 条完全匹配。这里统计产物，含不同配对和背景。逐序列判断与覆盖统计采用唯一去重代表。仪器测序误差、非靶核基因拷贝、引物竞争、DNA 降解和基质抑制均未建模。

完整序列均进分母。对片段与组装，有 WC2 产物或满足投影条件且整个窗口均为 A/C/G/T 才进入该方案的可评价分母。SD-Mix 判断无命中时要求最宽的 331–499 区间完整。4 条印太 SD-Mix 阳性仅覆盖部分长度组合，仍按实际命中计入。若严格要求最宽区间覆盖，SD-Mix 印太完全匹配为 1,773/1,878。背景片段只列命中数与总扫描数，不将窗口缺失直接解释为非靶排除能力。[common_panel.tsv](../results/common_panel.tsv) 只比较同时可评价的参考。

[comparison.tsv](../results/comparison.tsv) 汇总 3 套候选及 4 套对照。其它试验方案见 [assay_comparison.tsv](../results/assay_comparison.tsv)，其中 WP 列为完整参考，bg 与 frag_bg 为其他牡蛎完整和片段，talon 为该属完整和片段合计，ext 为科外及旧背景，GTbg 与 free 为其他牡蛎完整、片段及外部背景合计，gd 仅为广东实际命中数，shared 与 ga 仅计目标标签间共享，minWP 和 minGlobal 为第一轮投影估计。区域未知状态见 [regional.tsv](../results/regional.tsv)。

## 4　热力学及对照出处

Primer3-py 2.4.0，SantaLucia Tm 和盐修正。均为不带接头的具体变体。结构计算设为 60 °C，异源二聚体采用两者中较低的浓度近似。仅计算单方案内结构。默认模型每方向 500 nM，除以该方向的变体数，单价盐 50 mM、Mg²⁺ 2.5 mM、总 dNTP 0.8 mM。另设 Mi50 和 Mi200，均用单价盐 50 mM、Mg²⁺ 1.5 mM、总 dNTP 0.6 mM，前者为每条具体变体 50 nM，后者为每方向合计 200 nM。详见 [thermodynamics.tsv](../results/thermodynamics.tsv) 和 [structures.tsv](../results/structures.tsv)。表中零值可表示模型未预测发卡。未对高简并的 Leray–Meyer 做逐变体热力学计算。

|方案|默认 F Tm °C|默认 R Tm °C|默认最大正反差 °C|三模型最大正反差 °C|
|---|---:|---:|---:|---:|
|SD-Mix|55.10–58.88|55.01–59.47|4.37|4.79|
|SD|53.00–60.90|53.68–59.44|7.22|7.60|
|LD|54.80–60.77|55.09–60.66|5.86|5.86|

[公开序列](../sequences/controls.tsv) 的 MollCOI154、MollCOI253 来自 [Shi 等 2024 表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11140855/#Tab1)。MollCOI154 取 HTML 表格的连续 5 个 G，前引物 GC 为 45%。Uni-Minibar 取 [Meusnier 等 2008](https://doi.org/10.1186/1471-2164-9-214) 的 F1/R1。Leray–Meyer 取[对照论文表 I](https://academic.oup.com/plankt/article/46/6/581/7862687)中的 mlCOIintF 与 dgHCO2198。统一错配模型便于比较，并未复现不同课题的实验条件。

## 5　内区与配对证据

[insert_accessions.tsv](../results/insert_accessions.tsv) 保留非隔离 WC2 记录、原始名称和命中来源。[insert_labels.tsv](../results/insert_labels.tsv) 按去引物序列去重，ID 为 SHA-256 的前 16 位。SD、LD、SD-Mix 各有 182、352、192 个内区，对应多标签的分别有 13、13、15 个。共享标签不用于自动更名。[NC_056354.1](https://www.ncbi.nlm.nih.gov/nuccore/NC_056354.1) 与 KJ855241.1 的 1,617 nt COI 完全一致。DB1 与部分 *M. dianbaiensis* 共享内区。遇到记录冲突需看原始凭证、地理和独立核标记。

从既有 MiOyster 的 insert_accessions.tsv 导入 MiOyster-16S-SD 的完整、片段和补充组装记录，冻结为 [linked16S.tsv](../data/linked16S.tsv)。[paired16S.tsv](../results/paired16S.tsv) 仅按相同完整线粒体 accession.version 连接两种标记。[distances.tsv](../results/distances.tsv) 对 COI 有产物的跨标签完整记录组合，分别在同一标记的等长内区计算汉明距离。不同标记的非同源位置不直接比较。独立来源的片段没有强行配对。

## 6　复算与文件检查

在 markers/COI 目录使用 Python 3.10–3.12、[requirements.txt](../requirements.txt) 和 C++17 编译器。分离安装 Primer3 时可将 THERMO_PYTHON 指向另一个 Python 解释器。先验收，再按需复算。

```sh
shasum -a 256 -c SHA256SUMS
sh scripts/rebuild.sh
python3 scripts/audit.py
```

默认从冻结输入重新建立面板、投影、候选、扫描、独立核查和交付文件，无需联网。MAFFT 比对已冻结。如需从相同 CDS 重新比对可运行 `mafft --thread 3 --auto --quiet data/COI_anchors.fa > data/mt_alignment.fa`。可选的 scripts/import_16S.py 在 markers/COI 目录运行，读取仓库根目录的 16S 数据。若要另取新版，在 markers/COI 目录运行 `python3 scripts/download.py new_snapshot`，不要将新旧快照混用。文中的数值、选择表、离线页面说明和断言以这次快照为准。数据库变化后需重新评估候选与文字。
