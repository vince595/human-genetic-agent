# LDSC 与 scDRS 实操

[English](SCORES.md) · [首页](README.zh-CN.md)

LDSC 分析全基因组汇总统计，scDRS 则依据性状基因集计算每个细胞的相关评分。二者的输入和统计单位不同。HGA 将它们作为独立的登记动作。从 GWAS 获得基因集还需要单独记录基因映射和筛选方法。

## LDSC · h² / rg

[输入准备](https://github.com/bulik/ldsc/wiki/Heritability-and-Genetic-Correlation) · [Python 3 实现](https://github.com/CBIIT/ldsc)

HGA 本身使用独立的 Python 3.12 环境。LDSC 另建环境。以下 Linux 安装方式对应 CI 中使用的回归程序。其他上游工具可能需要另外的依赖。

~~~sh
git clone https://github.com/CBIIT/ldsc.git ldsc-src
git -C ldsc-src checkout 1f09cf0c5e61a38a281016fefcc1e0583cc78402
python3.10 -m venv .ldsc
.ldsc/bin/python -m pip install numpy==1.23.5 pandas==1.5.3 scipy==1.10.1 bitarray==2.9.2 nose
export HGA_LDSC="$PWD/ldsc-src/ldsc.py"
export HGA_LDSC_PYTHON="$PWD/.ldsc/bin/python"
~~~

输入为已经过 munge 处理、未按显著性截断的全基因组数据。需要唯一 SNP、A1、A2、带方向的 Z、正数 N。两项性状与参考数据需要相同的基因组版本和兼容的祖源。先核对效应方向及样本量，不可仅使用先导位点。

~~~json
{
  "tasks": ["ldsc"], "build": "GRCh38", "ancestry": "EAS",
  "ld_build": "GRCh38", "ld_ancestry": "EAS",
  "ldsc_sumstats": "data/a.sumstats.gz",
  "ldsc_ref": "refs/eas", "ldsc_weights": "refs/eas"
}
~~~

本接口使用合并前缀格式（`--ref-ld` 和 `--w-ld`）。示例需要 `refs/eas.l2.ldscore.gz` 和 `refs/eas.l2.M_5_50`。回归权重前缀只需其分数文件。不能把分染色体目录直接作为合并前缀。LD 分数和相应标记数应来自同一参考版本。

一份输入估计观测尺度 h²，添加 `"ldsc_other": "data/b.sumstats.gz"` 后估计双性状 rg。核查 `ldsc.tsv`、截距、标准误及 `ldsc.log` 中的合并位点数与警告。图区间为估计值 ±1.96 SE。不要依据不稳定估计推断共同机制。当前入口不覆盖易感性尺度换算和分层 LDSC。

## scDRS

[命令参考](https://martinjzhang.github.io/scDRS/reference_cli.html) · [上游代码](https://github.com/martinjzhang/scDRS)

~~~sh
python3.12 -m venv .scores
.scores/bin/python -m pip install 'numpy<2' 'pandas<3' 'anndata==0.11.4' 'scanpy==1.11.5' 'scdrs==1.0.2'
export HGA_SCDRS="$PWD/.scores/bin/scdrs"
export HGA_SCDRS_PYTHON="$PWD/.scores/bin/python"
~~~

Windows 对应路径为 `.scores\Scripts\scdrs`、`.scores\Scripts\python.exe`，用 PowerShell 环境变量指定绝对路径。不要与 PBMC 基准的 Scanpy 环境混装。

~~~json
{
  "tasks": ["scdrs"], "h5ad": "data/cells.h5ad", "scdrs_gs": "data/traits.gs",
  "scdrs_raw": true, "scdrs_controls": 1000, "scdrs_group": "cell_type"
}
~~~

- 使用已质控的人类 AnnData。细胞 ID 唯一，var_names 与基因集中的人类基因符号一致。`scdrs_raw` 为 true 时 X 存原始计数。已完成对数归一化时设为 false。HGA 不额外启用上游过滤。
- .gs 文件按制表符分隔，表头为 `TRAIT` 和 `GENESET`。每行一个适合作文件名的性状名，随后至少十个不同的基因，以逗号分隔，可用 `GENE:权重`。核查实际匹配的基因数量。可选 `scdrs_cov` 指向以细胞 ID 为索引的协变量表。
- 只评分时省略 `scdrs_group`。如指定 obs 中的分组列，HGA 将保存标准化对照评分并调用 `perform-downstream`。存储需求随细胞数、对照数和性状数的乘积增长。
- 结果位于 `scdrs.tsv` 和 `scores/`。细胞 pval 按性状分别进行 BH 校正。分组关联与异质性检验各有独立的蒙特卡洛 P 值。推断时应考虑供体相关性与分组多重检验。

## 从 GWAS 到单细胞评分

沿用 `scdrs` 任务，按起始数据指定 `scdrs_source`。默认 `gs` 读取已有基因集。使用 `pval` 或 `zscore` 时，在 `scdrs_stats` 中指定首列为 `GENE`、其他列为各性状统计量的表。使用 `magma` 时，同时登记 `magma` 任务，提供 `scdrs_map`（`GENE` 与 `SYMBOL` 两列且一一对应）及 `scdrs_trait`，即可按顺序执行 GWAS 质控、MAGMA 基因检验、基因名映射、`munge-gs` 和细胞评分。参见[完整研究配置](SCORES.md)。

`scdrs_top` 默认 1,000 个基因。`scdrs_weight` 可选 `zscore` 或 `uniform`。请检查映射丢失数和表达矩阵实际覆盖的基因。`scdrs_group` 用于分组检验，`scdrs_corr` 指定一个连续细胞属性，`scdrs_gene` 开启基因表达与评分的相关分析。评分中已使用的基因可能产生构造性相关。解释结果时应考虑同一供体内的细胞相关性。
