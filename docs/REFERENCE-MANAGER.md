# HGA 参考资源管理器

[English](REFERENCE-MANAGER.en.md) · [首页](README.zh-CN.md)

## 使用方法

从解压目录运行；同一套分析尽量使用同一个 HGA 工作区。

```bash
python start.py refs --question '准备 SMR 和 coloc 的参考文件'
python start.py refs --study my-study
python start.py refs --study my-study --download --budget-mib 512
python start.py run my-study --prepare-references --reference-budget-mib 512
```

安装 wheel 时可用 `hga --root /path/to/workspace refs …`。指定用户已有的同一个根目录，不需要在每个 study 下另下复本。自然语言使用中英文关键词与注册任务依赖图。不明确的否定或多个基因组版本会拒绝推断；可用 `--task`（可重复）消歧。研究输入不发送到网络。不加 `--download` 时，只检查。开启下载也只允许内置固定 HTTPS 资源，不接受来自提示词或配置文件的 URL。

## 本地查找、验收和复用

1. 首先使用注册研究配置中明确声明的路径；该路径缺失时提示人工修正，不悄悄换掉。
2. 主动登记包内已有参考：在工作区根目录放 `reference_library.json`。只能使用工作区内路径。多个符合条件的条目时不猜。研究用户数据（样本级表达、基因型、GWAS、VCF）必须自己声明。
3. 对白名单缺失文件，在同一工作区的 `.hga-reference-cache/` 下载并核对 SHA-256；已校验的缓存不发起第二次下载。损坏文件停下，不静默覆盖；先核实后由操作者移走。缓存不随源代码包分发。
4. normal `plan/run` 会复用满足条件的本地记录或已验证参考。下载不会擅自修改 `studies/*.json`，也不会选择教程数据当真实 LD。

```json
[
  {"role":"ld_panel","path":"references/GRCh38/EAS/panel","build":"GRCh38","ancestry":"EAS"},
  {"role":"gctb_ldm","path":"references/GRCh38/EAS/panel.ldm.shrunk","build":"GRCh38","ancestry":"EAS"},
  {"role":"clinvar_vcf","path":"references/clinvar/GRCh38/clinvar.vcf.gz","build":"GRCh38"},
  {"role":"gmt","path":"references/custom.gmt"},
  {"role":"cpic_catalogue","path":"references/cpic_gene-drug_pairs.xlsx"}
]
```

LD 联合匹配 build 和 ancestry，不从文件名、BBJ、UKB 等字样推断。SMR/COJO 使用同前缀 BED/BIM/FAM；GCTB SBayesR 使用 HGA 支持的单前缀 GCTB `.info/.bin`。在同时需要本队列 PLINK/GRM 与 LD 的任务中，先按单独研究流程准备，不自动拿 LD 样本替代本队列。常规 `plan` 仍会查缺失字段和依赖；数据格式、实际等位基因与遗传学适用性还需小样本试跑。

## 自动下载边界

- `--task gcta_tutorial` 列出 GCTA 官方测试资源；当前完整二进制下载没验收，不自动下载。`--task gctb_tutorial` 可显式预取 GCTB 的 GRCh37 EUR chr22 教程文件。两者都不是生产 LD，不会被 COJO、SMR、SBayesR 自动纳入。
- [GCTB 公开资源](https://gctbhub.cloud.edu.au/software/gctb/#Download) 包含很大的分块 LD 与专用 eigen 格式。当前不默认下载或拼接它们；选好兼容格式并确认祖源、build、许可、容量后再登记。GCTA Cohort GRM 用自己的基因型；真实 COJO 不默认用 1000 Genomes 或教程文件。
- GEUVADIS 和 PBMC3k 可用 `--task bench_geuvadis` / `--task bench_pbmc` 预取。Benchmark 会复用其已有 `bench-cache` 或公共资源缓存。
- ClinVar 在本版先复用已登记的本地 VCF 或 `references/clinvar/<build>/clinvar.vcf.gz`；列出对应 NCBI 官方目录，但公开大文件完整下载和 SHA-256 未验收，不列入自动下载白名单。
- CPIC 的白名单工作簿按实测快照校验。若官方滚动更新且校验值变更，缓存仍可复用；新下载会停下，不能悄悄改用未验证内容。也可从官网下载后显式传本地工作簿。只返回公开指南目录，不提供临床建议。
- 已有 gsMap 结果出图无需资源包；从头跑 gsMap 的 1.x 资源目录仍按上游要求准备。OSCA / GCTA 的其它原生命令按选定模式列参考，不能从工具名推断客户自己的队列文件。
- 下载预算默认 512 MiB，单次可设 1–4096 MiB。资源目录不是因搜到 URL 就获准自动下载；未固定来源、校验或不兼容格式只会提示。

MCP `prepare_references` 可由自然语言宿主调用。限定 study / question / 已知 tasks 和公开资源，默认只检查；确认授权才设置 `allow_public_download=true`。返回状态，不向模型返回本地文件路径或内容。
