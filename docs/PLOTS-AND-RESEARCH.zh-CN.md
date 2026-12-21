# 图表与研究辅助

[English](PLOTS-AND-RESEARCH.md) · [首页](README.zh-CN.md)

## 区域证据

SMR 或 coloc 运行可生成 regional.png、regional.pdf 和 regional.svg。在同一坐标轴上比较等位基因已对齐的 GWAS 与 cis-QTL，标记 SMR 工具变量，列出可用的 HEIDI 和 H0–H4。缺失的 HEIDI 不补值。优先选择共同检测且 H4 最高的特征。仅有 SMR 时选择 P 最小的结果。可通过 regional_feature 指定。该图不能替代精细定位或证明中介机制。

~~~sh
python start.py plot-region --run-dir results/runs/YOUR_RUN --feature YOUR_FEATURE --out figures/region
~~~

## 空间结果

~~~sh
python start.py plot-spatial --results sample_trait.csv.gz --coords sample.h5ad --out figures/spatial --score p
~~~

使用 gsMap 输出的 spot、beta、se、z、p 表，坐标来自 H5AD 的 obs_names 与 obsm 中的 spatial，或表头为 spot、x、y 的 CSV/TSV。每图一个样本，精确匹配点位 ID。灰色点表示无对应结果。p 颜色显示名义单侧 P 的负对数，方向看 beta 或 z。核对坐标方向后再使用 image、flip-x、flip-both。登记配置如下。

~~~json
{"tasks":["spatial_plot"],"spatial_results":"data/sample_trait.csv.gz","spatial_coords":"data/sample.tsv","spatial_score":"beta","spatial_orientation":"data"}
~~~

## 检索和富集

~~~sh
hga research gene BRCA1 --allow-public-lookup
hga research literature BRCA1 --allow-public-lookup
hga research enrich --genes query.txt --background tested.txt --gmt gene_sets.gmt
hga research annotation-qc --json upstream.json.gz --build GRCh38
~~~

经授权后，可向 NCBI 发送单个公开基因符号。禁止提交参与者记录或自由文本。PubMed 返回题录，不能自动证明科学结论。

本地 GMT 使用单侧超几何检验，在检测集合间进行 BH 校正。背景应为实际检测的基因。登记 gene_set_enrichment 使用 gene_list、gene_background 和 gmt。annotation_qc 使用 annotated_json 和 build，统计已有 Nirvana JSON 的注释覆盖，解压后限 32 MiB。

## 自动报告

打开运行目录内的 report.zh-CN.html，可用浏览器打印或导出 PDF。各类图单独保留 PNG、SVG、PDF。负荷检验图按 P 值排序，LDSC 展示估计与近似区间，scDRS 展示每个性状通过细胞层 BH 阈值的数量。共享时应同时保留相对路径下的图像，并先检查敏感字段。
