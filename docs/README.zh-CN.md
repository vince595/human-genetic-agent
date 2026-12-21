# Human Genetic Agent（HGA）

**v0.2.7 · GitHub 私有预览版，仅用于科研。**

[下载安装包](https://github.com/vince595/human-genetic-agent/releases/tag/v0.2.7) · [逐平台安装命令](INSTALL.md) · [English README](../README.md)

最快的方式是安装 **Python 3.12**，下载并解压 `HGA-0.2.7-source.zip`，在解压出的 `HGA` 目录运行 `python start.py`（Windows 也可用 `py -3.12 start.py`）。默认是**合成数据示例**，不用 Docker、R 或大模型密钥。

| 平台 | 推荐方式 |
| --- | --- |
| Windows | PowerShell 运行 Python 核心；全工具链用 WSL2 或 Docker Desktop 的 Linux 容器 |
| macOS | Python 核心本机运行；全工具链用 Linux/amd64 Docker，Apple Silicon 需仿真，正式大任务建议用 Linux x86-64 |
| Linux x86-64 | Python 核心可本机运行；统计遗传学全工具链优先用原生 Linux，也提供 Compose 配置 |
| 单细胞 | 独立 Python 3.13 环境运行 Scanpy/AnnData，不与 tensorQTL 的依赖混装 |

**这版能做什么：**GWAS 质控及作图、PLINK 剂量导出、cis-QTL 和 tensorQTL 数值核对、等位基因对齐和中间文件转换、GCTA GRM／单性状 GREML／COJO、GCTB SBayesR、SMR／HEIDI、coloc.abf、Scanpy 质控与供体 pseudobulk。GWASLab Agent 和 ClawBio 查询是可选集成。GCTA 和 OSCA 另有原生命令入口，可以直接传官方参数，不代表每项都已封装或验证。二分类 fastGWA-GLMM 尚未验收，不能把开发环境中的结果当作跨平台全链已验证。

**有几个 Skill？**当前包内有 **1 个** [Agent Skill](../skills/human-genetic-agent/SKILL.md)，不是一项分析配一个 Skill。CLI 有 **18 个登记的分析动作**；可选的本地 MCP 服务器提供 **3 个工具**：列出研究、规划步骤、运行已登记步骤。Skill 给宿主工作指引，不安装工具；CLI 真正执行，MCP 让兼容客户端调用它。可选的 HTTP API 只供本地使用。

仓库不包含受限研究数据或未发表论文材料，未发布到 PyPI。正式分析前请先核对祖源、基因组版本、样本及等位基因定义，并区分数值比对、流程实跑和独立科学验证。


**新增空间遗传学：**可选安装官方 gsMap 1.73.8，用于 GWAS 汇总统计与空间转录组整合。Linux x86-64（含 x86-64 Windows WSL2）在 HGA 目录执行 `python start.py gsmap install`，再用 `python start.py gsmap check` 检查安装。空间数据、GWAS 汇总统计和参考文件需另行准备。gsMap 不等于 bgsmap，不新增 Skill 或 MCP 工具。


**本版出图和检索：**SMR/coloc 区域对比图、gsMap 空间 LDSC 点位图，统一保存 PNG/PDF/SVG。新增本地 GMT 基因集富集和已注释 Nirvana JSON 的汇总质控，以及显式同意后发送单个人类基因符号到 NCBI 的基因或文献查询。[出图命令、输入格式和截图能力对照](PLOTS-AND-RESEARCH.md)。


**v0.2.7 新增：**人类短片段比对到指定参考窗口；本地 VCF 与同版 ClinVar 逐等位基因匹配；按公开基因名和药名查 CPIC 指南链接。[三个命令与输入要求](HUMAN-REFERENCE.md)。不生成个体用药、剂量建议或遗传扰动设计。


**参考资源管理：**`python start.py refs --question "准备 SMR 和 coloc 的参考文件"` 按任务列出输入及本地状态；查看后可为白名单公共资源授权下载，校验通过后复用。[完整命令和本地目录配置](REFERENCE-MANAGER.md)。
