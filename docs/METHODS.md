# MiOyster · 参考审核、选择依据与复算

版本日期 2026-12-19。项目由《Crassostrea 广义类群 eDNA 宏条形码引物设计》起步，保留初始设计的 WP、Global v0/v1 和六组公开比较序列。沿用 [edna_primer_designer](https://github.com/GUIBA-EX/edna_primer_designer) 的证据分层、[MiCucumber](https://github.com/GUIBA-EX/MiCucumber) 的错配梯度与内区判读、[MiLily](https://github.com/GUIBA-EX/MiLily) 和 [MiScle](https://github.com/GUIBA-EX/MiScle) 的普通/简并同坐标比较及逐变体检查。[MiPhyllo](https://github.com/GUIBA-EX/MiPhyllo) 提供一组海洋背景序列。S、SD、XS、XSD 为本项目的 16S 候选编号。

## 1　参考数据

[原始目录](../data/raw/)存储 NCBI nuccore 的七组 ESearch 返回值、检索式、时间、accession.version 清单与 EFetch GenBank 压缩分批文件。检索组之间有重叠。完整候选组查询 146 条，部分记录组 3,625 条，另取 21 条广东及争议记录、20 条补充记录、272 条科外双壳类、139 条珍珠贝属及 172 条选定属的线粒体参考。NC_007175 未由该次检索返回，另按 NC_007175.2 直接取回，其全序列与 AY905542.2 相同。三个仅有组装索引的 CM 号由 gbwithparts 补齐。原始题名、原名、分析标签、可用的凭证、地区、序列 SHA-256、分层及去重代表见 [manifest.tsv](../data/manifest.tsv)。空值代表未提供或未提取。

按 accession.version 合并，优先完整碱基记录。海洋背景来自 MiPhyllo 版本 5d73ee2d491d2d73442a0a557172520193c59fc2 的 analysis/Phyllodocida/16S/marine_background.fa 与同名 CSV。3,340 条中排除 16 条牡蛎科，再与新数据按登录号去重，新增 3,316 条。旧背景原样保存在 data/ 下，按线性片段处理。7,576 条是实际扫描的所有唯一登录号，含隔离及辅助组，不能用作目标覆盖分母。

|层|登录号数|说明|
|---|---:|---|
|complete|114|Ostreidae、标注线粒体、环状、题名含 complete genome、无 UNVERIFIED。层内去重 90 条，印太 41、大西洋 2、DB1 1、Talonostrea 1、其他牡蛎科 45|
|fragment|3,326|牡蛎科线粒体来源，且 rRNA feature 含 16S、large subunit 或 rrnL。层内去重 1,396 条|
|assembly|10|长片段或其他线粒体组装，单列并加入扩展评估|
|external_complete|436|其他双壳类 266、Pinctada 5 及其他选定属 165，覆盖有限，含淡水双壳类|
|external_other|142|科外其他片段或组装，单独查看|
|MiPhyllo|3,316|既有海洋参考，片段覆盖不齐|
|quarantine|27|UNVERIFIED 或关键名称冲突，仅审计|
|unconfirmed_LSU|205|缺明确线粒体来源的 LSU，仅供敏感性参照，可能包含核基因|
|exclude|93|不入主扫描，含旧库牡蛎及注释不足等，另有一条独立敏感性检查|

统计在各层内按分析标签与全长序列 SHA-256 去重，优先 NC_，再按登录号排序；不按引物命中选样。相同内区可来自多个全序列，多个登录号也可能出自同一样本。不同起点的环状序列未做旋转归一化。印太 WP 是设计标签，未将这十种一律认定为中国有分布。大西洋核心为 *C. tulipa* 与 *C. virginica*，扩展四种为 *C. corteziensis*、*C. rhizophorae*、*C. mangle* 和 *M. gryphoides*。*Talonostrea*、未定种、DB1、其他名称不混入这 16 个目标。

初始设计未保留旧版 manifest，无法还原其三条排除记录。本版重新取数并隔离所有 UNVERIFIED，保留原始结果，不沿用过去的 44/44、46/46 或 54 条背景分母。核查到的例子包括以下几项。

- *C. madrasensis* 与 *C. iredalei* 按初始分组并入 *M. bilineata*，*C. brasiliana* 并入 *C. tulipa*。部分数据库定义行仍写 *gasar*，采用当前记录 organism 的 *tulipa*。这些操作是分析分组，未对每个样本作分类学裁定。
- [NC_018763.1](https://www.ncbi.nlm.nih.gov/nuccore/NC_018763.1) 现有 organism 为 *Crassostrea* sp. DB1。其内区与部分 *M. dianbaiensis* 相同，仍保留两套标签。*M. belcheri* 和 *M. saidii* 完整示例为 MH051332.1 与 PV564049.1。
- [AB971935.1](https://www.ncbi.nlm.nih.gov/nuccore/AB971935.1) 属 COI，[AB971994.1](https://www.ncbi.nlm.nih.gov/nuccore/AB971994.1) 为同一样本 EMB07 的 16S。AJ553901.1 与 AJ553902.1 的定义为 *angulata* 而 organism 为 *gigas*，两者不进入覆盖与分种。
- AF092285.1 带 16S 注释但缺 organelle 字段，严格集排除。另扫此条可得到 S、SD、WP v1、Global v1 的 WC2 非完全匹配，见 [AF092285_sensitivity.tsv](../results/AF092285_sensitivity.tsv)。

## 2　候选与筛查

以 NC_001276.1 的原 v1 区为中心，针对同源模板保留 70 个待比组合。包含 4 个初始版本、6 个文献方案及 60 个局部测试组合。候选由有限窗口和已观察变异构建，未穷举其他 16S 区域。首轮比较前移或后移引物、改变长度和保留简并的得失，再将短版 R 移至更能区分其他牡蛎的内区。XSD 依据 NC_001276.1、MH051332.1、PV564049.1 的相同窗口生成最小 IUPAC 共识。K 与两个 R 产生 8 个理论组合，实际模板未必包含所有组合。in_ 系列尝试绕开涠洲岛两条参考的缺口，其中部分简并版本的预测发卡 Tm 超过 55 °C，因此未优先保留。选择时同时看目标保持、近缘背景、内区分辨率和变体 Tm。区域记录参与了复选，不能将其视为盲测。

[主扫描](../scripts/scan.cpp)按基因组注释处理环状边界，搜索双链相向 F 和 R，限制总长 70–450 bp、不超一圈；仅接受全产物为 A/C/G/T 的组合，不允许结合位点插缺。所有位置以原参考 1 起算，包括负链。模板 F、R 均转成寡核苷酸方向，错配字段记录从 5′ 数起的位置与引物到同向模板的变化。exact 为 IUPAC 双端全匹配。WC1、WC2 分别允许每端最多 1、2 处替换，末 3 位均须兼容。GT2 额外允许物理 G–T 配对。free 取消末端限制，WC3_free 允许每端最多 3 处替换。

[products.tsv](../results/products.tsv) 保存 WC3_free 或 GT2_free 满足任一种的全部坐标与内区；统计时必须筛相应列为 1。未匹配的局部比对片段默认未知，有完整同源区证据时才报告在本模型下未命中。对非 16S 引物，片段库结果不具跨标记比较意义。独立 Python 正则分块扫描与 C++ 位并行扫描在 60,295 条 WC2 产物中逐一核对方向、端点、长度、内区、重复数和完全匹配标志，51,538 条完全匹配，差异 0。[复核输出](../results/crosscheck.json)

[同源位点投影](../scripts/map_sites.py)以 NC_001276.1 的 17340–17790 为参照，Biopython 局部比对取双向最高分的第一条，匹配 +2、错配 −3、开缺口 −6、延伸 −1。要求四个边界有对应碱基，投影区 70–450 bp、无模糊字符，匹配数除以两跨度较大者至少 0.65。此为可评价性启发式规则。结合区有插缺单列，近端少于 5 nt 标 near_edge，PCR 衍生末端需警惕。完整记录、可定位记录或直接有 WC2 产物计入可评估分母。各标签单一代表优先完整参考，再片段和额外组装，各层优先 NC_、歧义少、较长、登录号靠前。*C. tulipa* FJ717606.1 在 S、SD 的前引物末端有相邻的两个 G，比对将缺口置于另一侧，导致内区偏 1 nt。[保留差异](../results/projection_disagreements.tsv)，实际 ASV 库统一按双端扫描截取。

[7 套 16S 方案共同面板](../results/seven_assay_intersection.tsv)含 15 个标签、278 条，SD 与 Global v1 各 277 条完全匹配，Gense 275 条。区分度使用去引物后的精确字符串，最近邻为单位代价编辑距离，16 个具名目标之外的冲突另看全部标签表。参考 ASV 库含配对 WC2 阳性的目标与背景，排除隔离、未确认 LSU 等。项目内 ID 为序列 SHA-256 的前 16 位，配合 assay 使用。未做丰度估计或分类置信度标定。

## 3　热力学与复算

[Primer3](https://primer3.org/manual.html) 采用 SantaLucia 双链 Tm 和盐校正。结构计算温度 60 °C，单价盐 50 mM。brief 情景为 Mg²⁺ 2.5 mM、总 dNTP 0.8 mM、每方向总浓度 500 nM。Mi50 和 Mi200 为 Mg²⁺ 1.5 mM、总 dNTP 0.6 mM，分别按每变体 50 nM 和每方向合计 200 nM。总浓度按变体数均分，异源二聚体用较低的单变体浓度近似。检查每个方案所有具体序列及两两组合，不模拟不同方案同管或接头。0 表示模型在设定条件下未报相应结构；margin 为最低双链 Tm 减最高结构 Tm。原 v0 在 brief 情景的最大发卡 Tm 63.91 °C，高于部分变体的双链 Tm。保留的四对在三个情景下结构 Tm 低于 55 °C，任意正反变体的 Tm 差小于 5 °C。这些是本次选择标准，不能代替实验效率。

在项目目录执行 `sh scripts/rebuild_16S.sh`。主流程以 Python 3.10、Biopython 1.87、C++17 运行；热力学以 Python 3.12、primer3-py 2.4.0 复算，单环境可直接使用 requirements.txt。分环境可将 THERMO_PYTHON 设为已装 primer3-py 的解释器。独立下载用 `python3 scripts/download.py fresh_raw`，需网络，动态数据可能变化，默认复算不联网。HTML 表格和查询由结果表生成，解释段落与审计断言针对本快照，更新数据后应同步复审。查阅时从 [逐种汇总](../results/species.tsv)、[分组对比](../results/comparison.tsv)、[配对差异](../results/complementarity.tsv)、[逐变体](../results/structures.tsv)、[公开引物出处](sources.tsv) 开始。
