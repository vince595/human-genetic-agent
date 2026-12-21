# Burden 分析 · Rare variant association

[English](BURDEN.en.md) · [中文入门](README.zh-CN.md) · [English overview](../README.md) · [RVTESTS manual](https://zhanxw.github.io/rvtests/)

Use independent samples and prespecified sets. Choose `burden` for an explicit SNP-to-set map and `rvtests` for genomic intervals on a Tabix-indexed VCF. These methods operate on individual-level genotype and phenotype data. GWAS summary tables alone cannot supply the required inputs.

## 先用合成数据验证

在源码包的 HGA 目录执行以下命令。第一条命令生成两个独立研究并执行定量模型。重复执行时改用 `python start.py run demo-burden`。

```sh
python start.py demo --burden
python start.py ask demo-burden-cc "做病例对照负荷分析"
python start.py run demo-burden-cc
python start.py verify RUN_ID
```

将 RUN_ID 换成运行返回的值。示例有 400 名虚构参与者。A、B 两组各有 3 个合格变异，common 组因频率过高被跳过。A 组有 15/92 名病例和 6/308 名对照携带变异，双侧 Fisher P 约为 1.61655 × 10⁻⁶。示例植入了效应，只用于核对程序。

启动器的工作目录是 `results/`。使用已安装的 CLI 时，把 `python start.py` 换成 `hga --root ./workspace`，相应地把以下研究文件放进 `workspace/studies/`。所有文件路径均相对于工作目录。请将人群数据保存在受控的本地目录。

## A. 按变异清单聚合 · Python

把以下示例保存为 `studies/rare.json`。将 data 目录下的文件替换为自己的数据。示例文件可在 `demo-burden-data/` 查看。

```json
{
  "tasks": ["burden"],
  "build": "GRCh38",
  "dosage": "data/dosage.tsv",
  "variant_sets": "data/sets.tsv",
  "burden_pheno": "data/trait.tsv",
  "covariates": "data/cov.tsv",
  "burden_model": "linear",
  "burden_max_eaf": 0.01,
  "burden_min_variants": 1
}
```

| 文件 | 表头及约束 |
| --- | --- |
| dosage | 前五列依次为 SNP、CHR、POS、EA、NEA，之后每列一个样本，列名为 IID。每行一个常染色体双等位变异，EA 剂量在 [0,2]。要求唯一 SNP 和位置，显式 A/C/G/T 序列。插入缺失需上游归一化。 |
| variant_sets | SET、SNP、EA、NEA。每行描述一个集合成员。可跨集合复用 SNP。单个集合不能重复同一 SNP。等位基因方向必须匹配。 |
| burden_pheno | IID、Y。每人一行，样本集合与基因型完全一致，可以乱序。必须在上游处理缺失及其编码。 |
| covariates | 可选，第一列 IID，其余为数值协变量，例如年龄、批次哑变量和祖源主成分。程序自动加入截距。 |

表格支持 TSV、CSV 及其 gzip 压缩形式。也可同时登记 `plink` 及 `bfile`，省略 dosage，使用既有的 PLINK SNV 导出流程。必须根据导出的 COUNTED 等位基因制作集合清单。

- **linear** 对每人求入选变异的 EA 剂量之和。用含截距及可选协变量的 OLS 检验定量性状。BETA 为每增加一单位总剂量对应的性状变化，SE 为常规线性模型标准误，P 来自双侧 t 检验。
- **fisher** 要求完整 0/1/2 硬调用。Y 为 0 对照、1 病例，移除 covariates 字段。至少携带一个 EA 计作一人。输出病例及对照的携带者与非携带者人数、样本 OR 和双侧 Fisher P。零格可能产生无穷 OR，需结合人数解读。
- 默认在全部样本中按 EA 总剂量除以 2N 计算频率，保留 0 < EAF ≤ 0.01。不会自动将常见 EA 翻转成另一等位基因。先定义拟检验的等位基因和功能掩码，再查看关联结果。

`burden.tsv` 给出每组状态及统计量，`burden_variants.tsv` 记录每个成员的频率和筛选原因。全部集合不可检验时运行失败，保留诊断文件。

## B. 按基因组区间聚合 · RVTESTS

HGA 使用 [RVTESTS v2.1.0](https://github.com/zhanxw/rvtests/releases/tag/v2.1.0) 的 `rvtest` 可执行文件。Windows x64 和 Linux x86-64 可显式下载安装。HGA 校验上游压缩包的 SHA-256，只提取该程序。Windows 上游提供的是 32 位程序，大型研究建议使用 Linux。也可以将 `HGA_RVTEST` 指向已安装的兼容程序。日常运行传入 `--noweb` 关闭上游版本查询。

```sh
python start.py fetch-tools --rvtests
```

将以下内容保存为 `studies/rare-vcf.json`。病例对照使用 `cc`，定量使用 `quant`。表型及可选协变量与 A 节格式一致。程序按 VCF 样本顺序对齐并将 0/1 转成 PED 的 1/2。请勿在原文件中提前转换。定量性状和协变量禁止使用 RVTESTS 的缺失码 -9。

```json
{
  "tasks": ["rvtests"],
  "build": "GRCh38",
  "rvtests_vcf": "data/cohort.vcf.gz",
  "rvtests_sets": "data/regions.set",
  "burden_pheno": "data/trait.tsv",
  "outcome_type": "cc",
  "rvtests_test": "exactCMC",
  "rvtests_max_maf": 0.01
}
```

- VCF 应已完成样本及变异质控、功能筛选和排序，包含完整双等位 GT，使用 1–22 的常染色体编号、BGZF 压缩和同目录的 `cohort.vcf.gz.tbi`。更换 VCF 后重新建立索引。两份文件均参与审计。程序传入 `--impute drop`，若结果中有效样本数缩减则拒绝汇总。
- regions.set 无表头。每行包含唯一集合名和同一基因组版本上的闭区间。以下为虚构示例。多个区间按坐标排序，组内不重叠。区间内所有满足条件的位点均可能入组。仅检验特定功能变异时应先在上游筛选 VCF。
- `cmc` 和 `zeggini` 支持 cc、quant 和可选数值协变量。`exactCMC` 仅支持无协变量的 cc。核检验使用 `rvtests_test` 值 `skat` 或 `skato`，均支持 cc、quant 和数值协变量。请分别登记研究。SKAT 汇总 Q 和 Pvalue，SKAT-O 另输出 rho。SKAT 的 PermPvalue 只保留在上游文件中，不作为 BH 校正输入。
- 这里的阈值传给上游 `--freqUpper`，按 MAF 筛选。与 Python 路径交叉核对前，确认计数方向、入组变异、样本和模型一致。

```text
GENE_A 1:100-102,1:250-300
GENE_B 2:500-600
```

```sh
python start.py refs --study rare-vcf
python start.py plan rare-vcf
python start.py run rare-vcf
```

检查 `rvtests.tsv`、原始 `rv.*.assoc`、`rv.log` 和 `rvtests_process.log`。上游未返回的集合标记为 not_returned，不能按阴性解释。无有效结果时运行失败。临时 PED 和协变量文件会在调用后清理，日志、运行清单和小样本计数仍须保密。

## 结果边界与复核

两条路径各自在本次运行中对得到有效 P 值的集合执行 Benjamini–Hochberg 校正（Q_BH）。多个表型、掩码或阈值联合筛选需另行定义检验家族。罕见变异检验可能受祖源、批次、测序覆盖率、亲缘关系及效应方向相反的影响。病例对照严重不平衡或极稀疏时要检查模型适用性。如需处理亲缘结构，请核对 [SAIGE-GENE+ 的模型与输入要求](PIPELINES.zh-CN.md)。

For a reproducible cross-check on Linux, install the test extras and pysam, run `hga fetch-tools --rvtests` inside the same virtual environment and execute `HGA_RVTESTS_INTEGRATION=1 python -m pytest -q tests/test_rvtests.py`. The test builds a synthetic indexed VCF, exercises nine model/outcome combinations and compares exactCMC against the Python carrier test. The remaining models have execution and output checks only.

[Burden test assumptions](https://pmc.ncbi.nlm.nih.gov/articles/PMC8267277/) · [Fisher test definition](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.fisher_exact.html) · [RVTESTS methods and file formats](https://zhanxw.github.io/rvtests/)
