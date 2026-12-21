# 人类参考工具

[English](HUMAN-REFERENCE.md) · [首页](README.zh-CN.md)

仅在有授权的本地工作区处理序列和个体数据。不要将 FASTA、VCF 或逐人结果上传到第三方模型。以下入口仅供研究使用。

## 在指定窗口比对短序列

~~~sh
python start.py research align-human --query query.fa --reference region.fa --region chr17:1001-1100 --build GRCh38
~~~

每份 FASTA 只含一条无歧义序列。参考为正链窗口，标识符须与声明一致，示例为 `>GRCh38:chr17:1001-1100` 的 100 个碱基。窗口 20–20,000 bp，查询 20–5,000 bp，长度乘积不超过 1,500 万。坐标为 1 起始闭区间。Biopython 对两条链评分，平分标为歧义。窗口内匹配不能判断全基因组唯一性。登记动作 `human_align` 需要 query_fasta、reference_fasta、reference_region 和 build。

## ClinVar 精确匹配

~~~sh
python start.py research annotate-vcf --vcf study.vcf.gz --clinvar-vcf clinvar_GRCh38.vcf.gz --build GRCh38 --out clinvar-QC
~~~

从 [ClinVar 官方渠道](https://www.ncbi.nlm.nih.gov/clinvar/docs/downloads/) 获得对应版本的本地文件。两个 VCF 的 reference 或 assembly 头均须可识别且一致。单次最多 100,000 条查询，限定主要核染色体的双等位 SNV，严格匹配染色体、位置、REF 和 ALT。不做坐标转换、链翻转或插入缺失解释。保留来源和审核标签。未匹配不能说明良性，匹配也不能替代诊断。登记 `clinvar_annotate` 使用 input_vcf、clinvar_vcf、build。报告不包含基因型或样本 ID，但位点仍可能敏感。

## 公开 CPIC 指南索引

~~~sh
python start.py research cpic --gene CYP2D6 --drug codeine --fetch-public
~~~

仅使用公开基因符号和通用药名。显式下载仅获取校验过的公开工作簿，查询在本地完成。离线可用 `--pairs 文件名.xlsx`。只提供链接和文献索引，不提供个人用药或剂量建议。请遵循 [CPIC 数据条款](https://www.clinpgx.org/cpic/pairs)。
