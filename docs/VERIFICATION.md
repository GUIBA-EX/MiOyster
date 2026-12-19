# 16S 复算检查

- 以冻结的 GenBank、MiPhyllo 参考及 baselines.tsv 在空结果目录运行 scripts/rebuild_16S.sh。两次生成的 TSV、CSV、FASTA、JSON、SVG 及 HTML 逐文件 SHA-256 一致。
- C++ 与 Python 用不同扫描方式核对 70 对引物、7,576 条参考。60,295 条 WC2 产物完全一致，其中 51,538 条双端完全匹配。该交叉核对仅验证实现，不能证明环境检出。
- 代表图的 21 个示例核对了模板方向与错配。NC_001276.1 上 S/SD 为 162 bp，XS/XSD 为 139 bp。两类内区长度分别是 122 和 95 bp。
- 使用本地 Chrome 检查桌面及 390 像素宽移动版报告，四组逐种数据与查询示例、CSV 和 FASTA 导出均可用。命令行以 S 库自身作查询，86 条内区得到 75 个单标签结果及 11 个多标签结果。
- 有 1 条 *C. tulipa* 记录在两个同坐标方案中的同源投影与实际扫描截取相差 1 nt。已在 projection_disagreements.tsv 保留两种边界，查询库使用实际引物位置。说明见 [METHODS.md](METHODS.md)。
