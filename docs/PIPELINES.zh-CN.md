# 外部分析工作流

[English](PIPELINES.md) · [首页](README.zh-CN.md) · [负荷检验](BURDEN.md)

请在独立工作区将每段 JSON 保存为 `studies/<编号>.json`，替换成实际文件路径。示例按研究分开，便于明确样本范围和检验家族。HGA 不自动下载队列数据、VEP 缓存或 GRM。

~~~sh
hga --root ./workspace refs --study ID
hga --root ./workspace plan ID
hga --root ./workspace run ID
hga --root ./workspace verify RUN_ID
~~~

启动器用法为 `python start.py plan ID`，研究文件位于 `results/studies/`。环境变量需在启动 CLI 或 MCP 服务的进程中设置，值使用绝对路径。程序及插件代码由操作者管理，各分析软件需单独安装。

## 1 · REGENIE

[官方参数](https://rgcgithub.github.io/regenie/options/) · [程序下载](https://github.com/rgcgithub/regenie/releases/tag/v4.1.3)

在 Linux x86-64 上将程序以 `regenie` 名称放入 PATH，或设置 `HGA_REGENIE`。先用完成质控的全基因组标记做预测，再用留一染色体预测值检验第二个 PLINK 数据集。省略 `test_bfile` 将使用第一套基因型。每个前缀对应 .bed/.bim/.fam 三件套。

~~~json
{
  "tasks": ["regenie"], "build": "GRCh38", "outcome_type": "quant",
  "bfile": "data/common", "test_bfile": "data/exome",
  "association_pheno": "data/traits.tsv", "phenotype_column": "Y",
  "association_covariates": "data/cov.tsv", "threads": 4, "regenie_block": 1000
}
~~~

表型表用空格或制表符分隔，表头示例为 `FID IID Y`。可选协变量表示例为 `FID IID age PC1 PC2`。IID 必须唯一，每份基因型都须匹配 FID/IID。协变量为完整数值，分析前处理缺失和 -9 编码。二分类用 `cc`，对照为 0，病例为 1。二分类第二步启用近似 Firth 校正。

集合检验需要同时提供 `regenie_sets`、`regenie_annotations` 和 `regenie_masks`，分别对应原生集合、注释及掩码定义文件。掩码使用最大基因型，`set_max_maf` 传给 AAF 分箱参数，默认 0.01。核查 `fit_pred.list`、.loco、`assoc_Y.regenie`、检验数及缺失统计量。LOG10P 表示 −log₁₀(P)。

## 2 · SAIGE-GENE+

[零模型](https://saigegit.github.io/SAIGE-doc/docs/set_step1.html) · [集合检验](https://saigegit.github.io/SAIGE-doc/docs/set_step2.html) · [稀疏 GRM](https://saigegit.github.io/SAIGE-doc/docs/createSparseGRM.html)

在同一环境安装 SAIGE 和 Rscript。将 `HGA_SAIGE_STEP1`、`HGA_SAIGE_STEP2` 指向同一版本的 step1_fitNULLGLMM.R 和 step2_SPAtests.R。若 Rscript 不在 PATH，设置 `HGA_RSCRIPT`。先按上游说明构建稀疏 GRM 及有序样本清单。第一步的标记集要覆盖方差比所需的 MAC 分类。

~~~json
{
  "tasks": ["saige_gene"], "build": "GRCh38", "outcome_type": "cc",
  "bfile": "data/variance_panel", "association_pheno": "data/traits.tsv",
  "association_covariates": "data/cov.tsv", "phenotype_column": "Y",
  "sparse_grm": "data/grm.mtx", "sparse_ids": "data/grm.mtx.sampleIDs.txt",
  "saige_chrom": 1, "saige_vcf": "data/chr1.vcf.gz",
  "saige_groups": "data/chr1.groups", "saige_annotations": "lof,missense:lof",
  "set_max_maf": 0.01, "threads": 4
}
~~~

表型格式同上。该工作流拟合稀疏 GRM 零模型，估计分类方差比，关闭 LOCO，按单条常染色体执行。使用带 .csi 索引的 BGZF VCF，基因型字段为 GT，原生分组文件的变异 ID 必须匹配。请在日志核查剔除样本和实际人数，`phenotypes_supplied` 表示提交行数。

~~~text
GENE1 var 1:100:A:C 1:250:C:G
GENE1 anno lof missense
~~~

同时查看 `saige.tsv`、标记清单和零模型诊断。Pvalue、Pvalue_Burden、Pvalue_SKAT 分别对应 SKAT-O、负荷检验和 SKAT。跨掩码最小 P 值只用于描述，应提前定义多重检验校正方案。

## 3 · VEP → LOFTEE → Burden

[Ensembl VEP](https://www.ensembl.org/info/docs/tools/vep/script/vep_options.html) · [LOFTEE GRCh38](https://github.com/konradjk/loftee/tree/grch38)

以下示例读取已注释 VCF，无需安装 VEP。使用 1–22 号常染色体上已归一化且 ID 唯一的双等位变异。剂量矩阵中 ID、染色体和坐标须一致，EA 对应 ALT，NEA 对应 REF。

~~~json
{
  "tasks": ["functional_masks", "burden"], "build": "GRCh38",
  "vep_vcf": "data/annotated.vcf.gz", "canonical_only": true,
  "mask_types": ["lof_hc", "missense", "lof_or_missense"],
  "dosage": "data/dosage.tsv", "burden_pheno": "data/y.tsv",
  "burden_model": "linear", "burden_max_eaf": 0.01
}
~~~

按 CSQ 表头定位字段。仅处理 PASS 或未标记过滤的记录，要求 Gene、Consequence、ALLELE_NUM=1，默认限定 CANONICAL=YES。高可信缺失功能要求 LoF=HC 且 LoF_filter 为空。`missense` 和 `synonymous` 分别匹配相应后果，组合掩码去除重复成员。请先检查 `mask_members.tsv` 与 `variant_sets.tsv`，再解释 `burden.tsv`。

实时离线注释时在 tasks 加入 `vep`，移除 `vep_vcf`，指定 `input_vcf`、`vep_cache_version`（与本机缓存一致的整数）及 `use_loftee`。宿主按下表配置。关闭 LOFTEE 时请选择错义或同义掩码。

| 环境变量 | 对应资源 |
| --- | --- |
| `HGA_VEP` | PATH 之外的 VEP 可执行文件 |
| `HGA_VEP_CACHE` | 包含 homo_sapiens/版本号_组装版本/info.txt 的根目录 |
| `HGA_LOFTEE_PLUGIN` | GRCh38 分支的 LoF.pm，同目录放配套模块 |
| `HGA_LOFTEE_ANCESTOR` | 祖先 FASTA 及 .fai，压缩时另需 .gzi |
| `HGA_LOFTEE_GERP` | 匹配版本的 GERP bigWig |
| `HGA_LOFTEE_CONSERVATION` | LOFTEE 保守性数据库 |

此插件入口只支持 GRCh38。清单对缓存元数据计算哈希，未遍历全部分片。请另行保存完整缓存、插件依赖和序列来源记录。注释 VCF 仍应按敏感文件处理。
