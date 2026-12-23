# 安装、配置与故障排查

[English](INSTALL.md) · [首页](README.zh-CN.md) · [正式发布包](https://github.com/vince595/human-genetic-agent/releases/tag/v1.0.0)

## 安装当前主分支

本次仍使用 `1.0.0` 版本号。建议在新的虚拟环境中从当前主分支安装，并用 `git rev-parse HEAD` 记录提交号。已有同版本安装且依赖已齐全时，在源码目录执行 `python -m pip install --force-reinstall --no-deps .`。外部软件与参考数据配置见[软件功能索引](UPSTREAM.md)。

~~~sh
git clone https://github.com/vince595/human-genetic-agent.git
cd human-genetic-agent
python -m venv .venv
# 激活环境后执行
python -m pip install ".[server]"
hga tools
~~~

## 历史发布包与平台配置

下方 wheel 和压缩包对应原始标签。使用本次扩展功能时，请从上述源码目录安装，可选依赖写作 `.[EXTRA]`。

- 首次使用推荐 Python 3.12。下载 `HGA-1.0.0-source.zip`，核对发布页的 `HGA-1.0.0-SHA256SUMS.txt`，解压到可写目录，在 HGA 内执行 `python start.py`。启动器使用 `.hga-env`，工作区为 `results/`。再次启动会重用本地环境。
- 需要固定路径供 MCP 客户端调用时，建议安装 wheel。HGA 没有发布到 PyPI。下载 wheel 后使用以下平台命令，不需要全局安装。
- Windows、macOS、Linux 都可以运行核心任务。Linux x86-64 是外部工具链的首选平台。Windows 可用 WSL2 的 Ubuntu。Apple Silicon 运行 Linux/amd64 容器需要仿真，未完成全套验证。

### Windows PowerShell

~~~powershell
Get-FileHash .\human_genetic_agent-1.0.0-py3-none-any.whl -Algorithm SHA256
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install ".\human_genetic_agent-1.0.0-py3-none-any.whl[server]"
.\.venv\Scripts\hga.exe --root .\workspace demo
.\.venv\Scripts\hga.exe --root .\workspace list
~~~

### Linux 和 macOS

~~~sh
shasum -a 256 human_genetic_agent-1.0.0-py3-none-any.whl
python3.12 -m venv .venv
.venv/bin/python -m pip install './human_genetic_agent-1.0.0-py3-none-any.whl[server]'
.venv/bin/hga --root ./workspace demo
.venv/bin/hga --root ./workspace list
~~~

Linux 也可以使用 sha256sum。只使用命令行时可省略 [server]。后文的 hga 指虚拟环境内的程序。

## MCP 与 HTTP

将 [Skill 文件夹](../skills/human-genetic-agent/) 复制到兼容宿主的 Skill 位置。它提供任务选择和复核指引，程序依赖另行安装。宿主使用的 MCP 配置示例如下。

~~~json
{
  "mcpServers": {
    "hga": {
      "command": "/absolute/path/.venv/bin/hga",
      "args": ["--root", "/absolute/path/workspace", "mcp"]
    }
  }
}
~~~

Windows 可用正斜杠写绝对路径，程序指向 .venv/Scripts/hga.exe。先用 list_studies 查看工作区，再用 plan_study 检查任务。prepare_references 默认只检查，run_study 只执行登记动作。不要将完整路径、原始基因型、个体表型或小样本计数送给外部模型。

HTTP 入口为 `hga --root ./workspace api --host 127.0.0.1`。建议设置 HGA_TOKEN 并使用 Bearer 头。仅用于可信本机，不能提供多租户隔离。

## 外部工具与隔离环境

| 需求 | 安装路线 |
| --- | --- |
| PLINK 与 Linux 遗传工具 | `hga fetch-tools` 安装 PLINK，Linux x86-64 上的 `hga fetch-tools --full` 还包括 GCTA、GCTB、SMR、OSCA 等。R 与 coloc 另装。 |
| RVTESTS | `hga fetch-tools --rvtests`，或设置 HGA_RVTEST。见 [Burden](BURDEN.md)。 |
| REGENIE、SAIGE-GENE+、VEP/LOFTEE | 使用独立的原生安装和可信资源，见 [队列与注释](PIPELINES.zh-CN.md)。 |
| LDSC、scDRS | 使用两个专用 Python 环境，见 [评分工作流](SCORES.zh-CN.md)。 |
| tensorQTL | 推荐 Linux。安装 wheel 的 [tensor] 扩展，公开基准还需 R coloc 5.2.3。 |
| Scanpy PBMC | 独立使用 Python 3.13 与 [singlecell]。单供体示例只能验证计数与质控。 |
| H5AD 空间坐标、局部序列比对、CPIC | wheel 分别安装 [spatial]、[alignment]、[pgxindex]。普通 CSV/TSV 空间坐标不需要 AnnData。 |

在 Linux x86-64 的源码目录可执行以下命令。安装 gsMap 需要额外磁盘空间和网络。自己的空间数据、GWAS 及匹配的上游参考文件另备。

~~~sh
python start.py gsmap install
python start.py gsmap check
python start.py gsmap run -- quick_mode --help
~~~

使用 Docker 引擎与 Compose v2 时可运行 `python start.py full`，会分别构建遗传和单细胞容器。完整 Compose 路线尚未端到端验收。直接运行上游命令可用 `hga native gcta -- --help` 和 `hga native osca -- --help`，此入口只供操作者本地使用。

## 常见问题

- CLI 找不到程序时检查宿主的 PATH、虚拟环境和 HGA_* 变量。终端的环境变量不一定会被桌面 MCP 宿主继承。
- 计划受阻时检查文件非空、工作区边界、基因组版本与祖源。请勿通过改写真实元数据绕过一致性检查。
- 运行失败时先看 manifest.json 的 status、error、commands 及对应日志。修复输入后重新运行，保留原目录供审计。
- 依赖冲突时隔离环境。不要在 HGA 核心环境内降级 pandas 来适配旧版 LDSC。
