# Human Genetic Agent（HGA）

**v0.3.0 · GitHub 私有预览版，仅用于科研。**

[下载安装包](https://github.com/vince595/human-genetic-agent/releases/tag/v0.3.0) · [逐平台安装命令](INSTALL.md) · [English README](../README.md)

最快的方式是安装 **Python 3.12**，下载并解压 `HGA-0.3.0-source.zip`，在解压出的 `HGA` 目录运行 `python start.py`（Windows 也可用 `py -3.12 start.py`）。默认是**合成数据示例**，不用 Docker、R 或大模型密钥。

## v0.3.0 试用罕见变异 Burden 分析

```sh
python start.py demo --burden
python start.py run demo-burden-cc
```

第一条生成 400 名虚构参与者并完成定量回归，第二条运行病例对照携带者检验。每次应看到两个集合完成检验、一个集合因频率过高被跳过。结果在 `results/runs/`。

有已建立索引的 VCF 时，可用 `python start.py fetch-tools --rvtests` 安装 RVTESTS，按 [Burden 指南](BURDEN.md) 登记 CMC、Zeggini 或 exactCMC 任务。

## 平台与功能

| 平台 | 推荐方式 |
| --- | --- |
| Windows | PowerShell 运行 Python 核心；全工具链用 WSL2 或 Docker Desktop 的 Linux 容器 |
| macOS | Python 核心本机运行；全工具链用 Linux/amd64 Docker，Apple Silicon 需仿真，正式大任务建议用 Linux x86-64 |
| Linux x86-64 | Python 核心可本机运行；统计遗传学全工具链优先用原生 Linux，也提供 Compose 配置 |
| 单细胞 | 独立 Python 3.13 环境运行 Scanpy/AnnData，不与 tensorQTL 的依赖混装 |

**这版能做什么：**GWAS 质控及作图、PLINK 剂量导出、cis-QTL 和 tensorQTL 数值核对、等位基因对齐和中间文件转换、GCTA GRM／单性状 GREML／COJO、GCTB SBayesR、SMR／HEIDI、coloc.abf、Scanpy 质控与供体 pseudobulk。GWASLab Agent 和 ClawBio 查询是可选集成。GCTA 和 OSCA 另有原生命令入口，可以直接传官方参数，不代表每项都已封装或验证。二分类 fastGWA-GLMM 尚未验收，不能把开发环境中的结果当作跨平台全链已验证。

## 如何接入 Agent

随仓库提供的 [Agent Skill](../skills/human-genetic-agent/SKILL.md) 指导宿主选择和复核分析。CLI 提供 22 个登记动作，运行 `python start.py list` 查看当前清单。可选的本地 MCP 服务提供 `list_studies`、`plan_study`、`prepare_references` 和 `run_study` 四个工具。离线 `ask` 只做关键词规划。HTTP 服务仅供本地使用。

## 专题指南

- [Burden 分析](BURDEN.md) 包括样本和等位基因校验、协变量回归、携带者检验及 RVTESTS 接入。
- [参考资源管理](REFERENCE-MANAGER.md) 可按任务检查本地输入，并在明确授权后缓存白名单公共资源。
- [空间遗传学、绘图与检索](PLOTS-AND-RESEARCH.md) 介绍 gsMap、区域图、GMT 富集及文献检索。官方 gsMap 1.73.8 需 Linux x86-64。
- [人类参考工具](HUMAN-REFERENCE.md) 覆盖局部序列比对、ClinVar 匹配和 CPIC 指南索引。
- [验证记录](benchmark-v022.md) 说明此前的公开数据核对范围。完整 Docker 流程及二分类 fastGWA-GLMM 仍待验证。

仓库未发布到 PyPI。研究数据请留在受控的本地工作区。正式分析前应核对祖源、基因组版本、样本和等位基因定义。
