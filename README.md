# Human Genetic Agent (HGA) 0.2.2

面向人类统计遗传学的本地科研工具。CLI、MCP 和 HTTP 共用受研究清单约束的分析计划；可以审计每次运行的输入、命令、版本和输出。离线 `ask` 使用关键词规划，不是独立大语言模型，也不提供临床用途。当前仅交付私用包，不对外发布；第三方软件、数据和授权不随包分发。

[HGA-Bench 验证说明](docs/benchmark-v022.md)

## 快速运行

核心包支持 Python 3.11 及以上，遗传学容器用 3.12；最新 Scanpy／AnnData 在独立 Python 3.13 环境。解压源码包后：

```text
python start.py
python start.py bench --suite geuvadis
python3.13 start.py bench --suite pbmc
```

第一个命令创建隔离 Python 环境并跑合成示例；后两个命令下载校验固定的公开示例数据，仅在 `results/` 中处理。全链需 Linux x86_64 软件及 R/coloc；Docker/Compose 安装完毕后可运行 `python start.py full`，依次执行 3.12 遗传学和 3.13 单细胞容器。Windows 或 macOS 可以通过 Linux 容器运行，完整容器在本轮 Windows 宿主未直接构建验证。

独立安装用 `python -m pip install <wheel路径>`；遗传学和单细胞的依赖分别安装：遗传学 Python 3.12 环境用 `python -m pip install "<wheel路径>[server,tensor]"`；单细胞 Python 3.13 环境用 `python -m pip install "<wheel路径>[singlecell]"`。不要合装两个 extras。GCTA、GCTB、SMR、PLINK 与 R 为外部程序，在 PATH 或 `HGA_GCTA64`、`HGA_GCTB`、`HGA_SMR`、`HGA_PLINK`、`HGA_PLINK2`、`HGA_RSCRIPT` 分别指定。Linux x86_64 上可显式运行 `hga fetch-tools --full` 获取固定来源并校验工具；R 及 coloc 需另行安装。不要用不同平台的二进制冒充同一版本。

```text
hga --root workspace list
hga --root workspace plan STUDY --tasks tensorqtl
hga --root workspace run STUDY --tasks convert
hga --root workspace run STUDY --tasks cojo
hga --root workspace run STUDY --tasks sbayesr
hga --root workspace run STUDY --tasks smr
hga --root workspace run STUDY --tasks coloc
hga --root workspace verify RUN_ID
```

这些任务不是把上一软件的输出强制喂给下一软件。QTL、变异/样本核对和格式合同进入 SMR/coloc；COJO 和 SBayesR 从各自注册的 GWAS 与匹配的 LD 参考独立运行。不得把 COJO 筛选后的 lead SNP 或 GCTB 后验当作 coloc 区域原始汇总统计。

## 功能与格式合同

| 功能 | 工具／入口 | 验证与边界 |
|---|---|---|
| 基因型 | PLINK 1.9、PLINK 2 | 1.9 `plink` 将 BED 转为 COUNTED 等位基因剂量，并验证 FAM 顺序与 IID；PLINK 2 在公开基准负责 PGEN→BED 和回归参考。 |
| QTL | `cis_qtl`、`tensorqtl` | 协变量调整、按 IID 匹配和 cis window；tensorQTL 数值不一致超阈值会失败。全局 pair BH 不是 eGene FDR；首版不支持 trans 或置换 eGene FDR。 |
| 中间格式 | `convert` | 转出 PLINK dosage、tensorQTL phenotype BED/协变量、SMR 查询、coloc 配对表；CIS TSS 为 1-based，BED 为 0-based。严格核对 ID、坐标、构建、效应方向与参考频率；回文、冲突与缺失有独立排除原因；只在明确 EA 互换时反转效应和频率。 |
| GCTA | `grm`、`greml`、`cojo` | GRM/GREML 合成验证与 COJO 真实公开单区段运行分别报告。此处不代表全基因组 COJO 或真实遗传力估计经独立重复。 |
| GCTB | `sbayesr` | 对固定匹配 LD 或单区域新建 full LD 执行 SBayesR；日志与输出检查不能代替收敛诊断、预测评估或 SBayesRC。 |
| SMR／HEIDI | `smr` | 从受控 query 生成 BESD 后调用 SMR。固定科学基准使用 1.4.3。HEIDI 运行不是因果验证。 |
| 共定位 | `coloc` | R coloc 5.2.3 的 `coloc.abf`；独立重算定量 ABF 后验。单因果变异假设，不等同于 SuSiE 多信号共定位。 |
| 单细胞 | `single_cell`，AnnData／Scanpy | H5AD 原始整数 counts QC，支持 donor 和 cell-type 分组的 pseudobulk，绝不能把细胞作为独立供体。PBMC 3k 为单供体，只验证 QC/矩阵合计。 |
| 辅助 | GWASLab、ClawBio | 通过可选依赖执行已登记任务；ClawBio 仅在显式启用公开 rsID 查找时发送该 rsID，不出传原始表。 |

注册清单为工作区下 `studies/<ID>.json`。临床或受控输入保持本地，经授权后由本地研究者配置；分发文件不含业务数据。常用文件契约：

- GWAS CSV/TSV（支持 gzip）：`SNP CHR POS EA NEA EAF BETA SE P N`。二分类效应必须显式为 log(OR)，EAF 为 EA 频率。
- QTL dosage：`SNP CHR POS EA NEA` 后接样本列，0–2 为 EA 剂量。性状：`FEATURE CHR TSS` 后接相同样本；协变量首列 `IID`。HGA 严格按 ID 对齐，不按行或列位置猜测。
- PLINK1 使用 `bfile` 前缀。GCTA GREML 性状为无表头 `FID IID phenotype`；`qcovar` 为同样 ID 和数值协变量。
- COJO/SMR/SBayesR 明确登记 `build`、`ancestry`、`ld_build`、`ld_ancestry` 与 LD 输入。定量 coloc 需 `outcome_sd`，病例对照需设 `outcome_type=cc`。
- 单细胞注册 `h5ad`，如整数原始计数在层中请指定 `counts_layer`。设置 `donor_key`，可加 `cell_type_key` 和 `min_cells` 生成供体聚合矩阵。

## 输出与分发

一次运行在新的子目录中落盘；失败运行留日志与清单，不能按完成结果解释。`verify` 检查输入、工具入口和输出文件 SHA-256；若在宿主通过包装器运行 Linux 工具，入口 SHA-256 不是客体所有组件的哈希，完整复现还需记录客体程序与依赖。安装轮及源码私用包：`python release.py --out dist/new-build`，只打包 allowlist，不附带任何工作区、工具可执行文件、凭证或下载缓存。CI 配置只构建/测试，不包含发布流程。

基准现阶段只证明工具可调用、固定条件下数值和错误检查可复现。选定的 GEUVADIS 位点是同一表达性状的人为分组，不是真实 QTL×疾病独立证据，不可据此写定因果或可泛化性能。

Windows 可用 Python 3.13 的完整解释器路径运行 `start.py bench --suite pbmc`；如果系统装有 Python Launcher，也可用 `py -3.13 start.py bench --suite pbmc`。Python 3.12 的遗传学环境不需要更新全系统；单细胞脚本单独使用自己的 3.13 环境。

安装 `[server]` 后，在本地用 `hga --root workspace mcp` 接入支持 stdio 的客户端，或用 `hga --root workspace api --host 127.0.0.1` 运行本地 Web API。对接其他平台时传已注册的 study ID，不从对话自由拼接外部命令。多用户服务的权限隔离、数据治理、异步调度及公开端点不属于此私用包。

### Full GCTA and OSCA command-line access

On Linux x86-64, run `hga fetch-tools --full` to install the pinned official
GCTA 1.95.4 and OSCA 1.22 executables alongside the existing tools. The
Linux installer also fetches the two required Intel MKL 2022.1 runtime files
for OSCA; install the OS package providing libuuid.so.1 on minimal distributions.
The
explicit `native` command forwards upstream flags directly, without an HGA
feature allowlist. For example, from a directory containing the named inputs:

```sh
hga native gcta -- --bfile cohort --make-grm --out cohort_grm
hga native osca -- --efile expression.tsv --gene-expression --make-bod --out expression
```

`hga native --job-dir PATH gcta -- ...` (or `osca`) sets the input directory.
In the existing Windows HGA development installation, `python start.py native
--job-dir PATH gcta -- ...` uses the project-local Linux runner. Set relative
input paths and a simple output prefix. Use a dedicated input directory under
128 MiB; use native Linux for large jobs. The Windows Linux runner is not part
of the portable source or wheel.

This direct command does not add automated input conversion, result parsing,
or HGA-Bench coverage to every upstream option. Use the Yang Lab manuals for
[GCTA](https://yanglab.westlake.edu.cn/software/gcta/) and
[OSCA](https://yanglab.westlake.edu.cn/software/osca/).
