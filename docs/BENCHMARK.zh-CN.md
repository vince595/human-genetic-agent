# HGA 公开数据开发基准

[English](BENCHMARK.md) · [验证范围](VALIDATION.zh-CN.md)

以下为项目开发阶段记录的测量值，不能替代当前版本的实跑。原始环境信息可在[归档基准](https://github.com/vince595/human-genetic-agent/blob/4e641ae3b068485179d880e7a935cf579cf2af67/docs/benchmark-v022.md)中复核。

- 主数据为 Broad tensorQTL 官方教程中的 GEUVADIS（GRCh38）。示例固定 chr18、ENSG00000168461.12，TSS 两侧 50 kb。公开原始供体与基因型不随分发包提供；清单记录原始 URL 与 SHA-256。
- 445 名供体被确定性分割为 223/222；两个分组回归的是同一表达性状，均用 26 项协变量；445 人合并用于 LD。不是独立疾病 GWAS、不是 LD 外部验证，也不是盲测位点。
- PLINK 2 是 HGA OLS 的独立数值参考。记录 368 组 beta、SE、log10(P) 的误差；tensorQTL 单独复核。50 个回文变异按保守规则排除，余 318 个配对用于 SMR/coloc。人工互换 EA 并同时反转剂量后，验证方向恢复；供体不匹配须失败。
- COJO 与短单链 SBayesR 关注执行有效性、有效输出和形状。未做多链收敛、跨数据集 PRS 或因果评估。HEIDI 仅验证流程和有效输出；SMR 的 ratio/delta-method 分开做数值比对；coloc 的 5 个 ABF 后验独立核算。
- PBMC 3k 为 Scanpy 官方单供体示例：2700 细胞、32738 特征、6390631 原始计数。仅验证矩阵及 QC，不能验证供体层效应。
- 三类结果要分开：启动并完成（执行）、数值及错误处理（正确性）、预设大样本跨数据集验证（尚未完成）。下一步先冻结单一外部数据集、位点和容差，可用公开 eQTLGen Phase I × 2018 CAD 参考结果；外部 BESD/summary ingest 仍需实现检验。

## 独立疾病参考的数值核验

另由独立验证在公开的 eQTLGen Phase I 全血 × 2018 冠心病发布结果 [cad_2018.smr](https://download.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/SMR_results/cad_2018.smr) 上进行只读重算。该文件 2,926,395 字节，SHA-256 为 `158ad6abf75f8e99759444b57b52da6db5f951dc71a71c55549ecd0025e184c3`，不随包分发。15,525/15,525 个探针的 ratio、delta-method SE 和 χ² P 与已发布结果一致（最大相对 β 差 8.21×10⁻⁶、SE 差 8.11×10⁻⁶，最大绝对 log10 P 差 2.02×10⁻⁵）。15,420 个探针提供有效 HEIDI 值，105 个未提供。此核验只用发布结果表内的效应与 SE，不是原始 eQTL/BESD、GWAS、LD 的原生 SMR 重跑，也没有复算 HEIDI。

## 参考测量

实际在 Windows 宿主验证；遗传工具中 GCTA、GCTB、SMR 用本机 Linux 虚拟环境运行官方二进制，单细胞另用本机独立 Python 3.13。Docker/Compose 配置有启动分流单测，但这个宿主无 Docker，不等同于容器端到端验证。

遗传公开基准 bench-786c3bfc93：18/18；单细胞公开基准 bench-fabe7cc129：4/4。

| 软件／环节 | 实跑版本 | 实测结果 |
|---|---|---|
| PLINK 1.9 | 1.9.2 | 445 samples x 368 SNP |
| PLINK 2 | 2.0.0-b.1.6 | 368 matched estimates |
| HGA cis-QTL | 开发基准 | 223 discovery donors, 368 nominal pairs |
| tensorQTL | 1.0.10 | 368/368 concordant |
| HGA format converter | 开发基准 | 318 aligned, 50 excluded |
| GCTA GRM | 1.95.4 | 240 samples x 1000 SNP |
| GCTA GREML | 1.95.4 | h2=0.557079, SE=0.178014 |
| GCTA COJO | 1.95.4 | 1 result row |
| GCTB SBayesR | 2.5.5 | 368 nonzero posterior effects; no convergence validation |
| SMR + HEIDI | 1.4.3 | P_SMR=3.527334e-34; 1 HEIDI |
| coloc | 5.2.3 | H4=0.998999994146; same phenotype in split cohorts |
| Scanpy / AnnData | 1.13.1 / 0.14.0 | 2700 x 32738; total=6390631 |

可复查的关键阈值结果：

| 检查 | 实测 | 规则 |
|---|---:|---|
| geuvadis_integrity | True | eq True |
| aligned_PLINK2_pairs | 368 | eq 368 |
| maximum_abs_beta | 4.9864674e-07 | le 1e-06 |
| maximum_abs_se | 4.9823023e-07 | le 1e-06 |
| maximum_abs_log10_p | 1.7907987e-06 | le 1e-05 |
| palindromic_exclusions | 50 | eq 50 |
| SMR_coloc_pairs | 318 | eq 318 |
| allele_swaps_detected | 318 | eq 318 |
| oriented_beta_max_drift | 6.9388939e-16 | le 1e-10 |
| donor_mismatch_rejected | True | eq True |
| tensorQTL_concordant | 368 | eq 368 |
| COJO_nonempty | True | eq True |
| SMR_HEIDI_available | 1 | eq 1 |
| coloc_posterior_available | 1 | eq 1 |
| coloc_independent_max_posterior_drift | 3.3306691e-16 | le 1e-10 |
| SMR_independent_relative_p_drift | 1.9765874e-05 | le 0.0003 |
| SBayesR_rows | 368 | eq 368 |
| SBayesR_nonzero | True | eq True |
| pbmc_integrity | True | eq True |
| PBMC_cells | 2700 | eq 2700 |
| PBMC_features | 32738 | eq 32738 |
| PBMC_counts | 6390631 | eq 6390631 |
