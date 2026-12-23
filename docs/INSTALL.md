# Installation and verification

[中文](INSTALL.zh-CN.md) · [Back to HGA](../README.md) · [Original release](https://github.com/vince595/human-genetic-agent/releases/tag/v1.0.0)

## Current source revision

The main branch retains version `1.0.0`. Install from a clean checkout to use the extended workflows. Record `git rev-parse HEAD` for reproducibility. A previous wheel with the same version can be replaced in your environment with `python -m pip install --force-reinstall --no-deps .` if the dependencies are already installed.

~~~sh
git clone https://github.com/vince595/human-genetic-agent.git
cd human-genetic-agent
python -m venv .venv
.venv/bin/python -m pip install ".[server]"
.venv/bin/hga tools
~~~

On Windows replace `.venv/bin/python` with `.venv\Scripts\python.exe`. See [entry points](UPSTREAM.md) and the method guides for external programs. The installer does not fetch licensed resources or arbitrary model files.

## Original release archives and platform options

The following wheel and archive examples refer to the historical tag. To run current features, use the checkout above and install extras from `.[EXTRA]`.

- **Try the synthetic demo:** on Linux, Windows or macOS install Python 3.12; download and extract `HGA-1.0.0-source.zip`, then run `python start.py` from its `HGA/` directory. No Docker, R, external genetics executables or account keys are needed.
- **Install the CLI:** download the wheel from the release and use the platform commands below. Pass `--root` before the subcommand; select a directory you can write to.
- **Run with the latest pinned backends:** use native Linux x86-64 (recommended for research data), or use the provided Linux/amd64 Compose configuration. On Windows, use a Linux x86-64 WSL2 distribution or Docker Desktop in Linux-container mode. On Intel macOS, Docker Desktop runs the Linux image; Apple Silicon uses amd64 emulation. This is not a claim of native macOS/Windows parity for every analysis.
- **Run single-cell QC:** use a separate Python 3.13 environment; do not combine the `tensor` and `singlecell` extras in one environment.

Check the downloaded asset against `HGA-1.0.0-SHA256SUMS.txt`. Use `sha256sum FILENAME` on Linux, `shasum -a 256 FILENAME` on macOS, or `Get-FileHash FILENAME -Algorithm SHA256` in PowerShell.

### Linux or macOS: CLI in a virtual environment

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install ./human_genetic_agent-1.0.0-py3-none-any.whl
.venv/bin/hga --root ./workspace demo
```

A source checkout also supports `.venv/bin/python -m pip install .`, from the repo root. A GitHub-generated source archive does not contain the wheel; use the uploaded HGA bundle when you want the wheel and launcher together.

### Windows: PowerShell

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install .\human_genetic_agent-1.0.0-py3-none-any.whl
.\.venv\Scripts\hga.exe --root .\workspace demo
```

These commands do not require PowerShell activation or global policy changes. If Python Launcher is unavailable, substitute the full path to your Python 3.12 executable for `py -3.12`. The project-local virtual Linux runner used for development is not shipped. Use WSL2 or Docker for the portable Linux backends.

### Native Linux x86-64: external genetics tools

In the Python 3.12 environment, install the `tensor` extra and explicitly fetch the pinned external tools. Install R and its `coloc` package for the coloc workflow; OSCA needs the system library `libuuid.so.1` (package `libuuid1` on Debian/Ubuntu).

```sh
.venv/bin/python -m pip install './human_genetic_agent-1.0.0-py3-none-any.whl[tensor]'
.venv/bin/hga fetch-tools --full
Rscript -e 'stopifnot(requireNamespace("coloc", quietly = TRUE))'
.venv/bin/hga --root ./workspace bench --suite geuvadis-full
```

For the pinned benchmark use R coloc **5.2.3**. The full installer downloads PLINK 1.9/2, GCTA, GCTB, SMR, OSCA and the matching supplemental OSCA MKL runtime libraries; allow time and disk space for these downloads. Use upstream executables only where allowed: set `HGA_GCTA64`, `HGA_OSCA`, `HGA_GCTB`, `HGA_SMR`, `HGA_PLINK`, `HGA_PLINK2` or `HGA_RSCRIPT` to the executable path if supplying your own. To install only PLINK, omit `--full` (bundled downloader targets Windows and Linux x86-64).

Direct GCTA/OSCA example commands, from a directory containing the named inputs:

```sh
hga native gcta -- --bfile cohort --make-grm --out cohort_grm
hga native osca -- --efile expression.tsv --gene-expression --make-bod --out expression
```

Use `hga native --job-dir PATH gcta -- ...` to run in a specific directory. Review source data and upstream options before running; direct commands are not exposed to MCP as arbitrary arguments.

### Docker Compose: both full benchmark suites

Use Docker Engine with Compose v2, or Docker Desktop. From a source checkout or extracted HGA source bundle:

```sh
docker compose version
python start.py full
```

On Windows the launcher can also be called as `py -3.12 start.py full`. The first command only checks Compose. The second builds a Linux/amd64 genetics container and a separate Python 3.13 single-cell container and runs the two benchmark suites. It needs an internet connection on first setup; results are written to `results/`. It mounts that directory, not your entire home directory. Full container builds and Apple Silicon emulation are not part of the reported release validation; use native Linux for untested or large jobs.

### Standalone single-cell environment

```sh
python3.13 -m venv .venv-sc
.venv-sc/bin/python -m pip install './human_genetic_agent-1.0.0-py3-none-any.whl[singlecell]'
.venv-sc/bin/hga --root ./workspace-sc bench --suite pbmc
```

On Windows, use `py -3.13 -m venv .venv-sc`, then `.\.venv-sc\Scripts\python.exe` and `.\.venv-sc\Scripts\hga.exe`. The PBMC example is one donor and validates QC and count handling, not donor-level association or sc-eQTL.

## Agent Skill, MCP and HTTP

Copy the entire [`skills/human-genetic-agent/`](../skills/human-genetic-agent/) directory into your host's own Skill location. Keep `SKILL.md` inside that directory. Skill configuration is host-specific and independent of installing the Python command or server. The installed HGA command provides the actual execution.

Install the optional local server with `python -m pip install './human_genetic_agent-1.0.0-py3-none-any.whl[server]'` within your CLI environment. In a host that accepts a JSON MCP server map, use:

```json
{
  "mcpServers": {
    "hga": {
      "command": "/absolute/path/to/.venv/bin/hga",
      "args": ["--root", "/absolute/path/to/workspace", "mcp"]
    }
  }
}
```

On Windows, supply the absolute `hga.exe` path and escape backslashes in JSON (or use forward slashes). The server returns results for registered study IDs only. For local HTTP, use `hga --root ./workspace api --host 127.0.0.1`; do not expose it to the internet. To add optional GWASLab, install the `gwaslab` extra; for ClawBio, supply its executable via `PATH` or `HGA_CLAWBIO` and opt into public lookup on a study-by-study basis.

## Troubleshooting

- **Install succeeds but `hga` is not found:** call the executable from the virtual environment instead of using the global shell.
- **Plan not ready:** run `hga --root ./workspace list` and `hga --root ./workspace plan STUDY`; examine the listed paths, declarations and missing backend. Do not change the declared genome build or ancestry just to bypass a check.
- **Linux binary does not start on Windows or macOS:** use a supported Linux environment, not the same executable on the host OS. For OSCA, check the system libuuid and use the pinned installer for its supplemental MKL files.
- **Dependency solver conflict between Scanpy and tensorQTL:** use separate virtual environments as above.
- **Failure in a research run:** retain the manifest and logs, inspect the failed step, and do not interpret partial files as results.

## Optional: official gsMap for spatial GWAS

Use **Linux x86-64** with Python **3.12** (3.11 is also accepted) and the OS Python venv component. On Windows with an x86-64 host, run the Linux commands in Ubuntu WSL2. Native Windows, macOS and ARM are not supported by this HGA integration. The existing HGA core installation is unchanged on those platforms.

From the source bundle's `HGA/` directory:

```bash
python start.py gsmap install
python start.py gsmap check
python start.py gsmap run -- quick_mode --help
```

With the HGA wheel installed, use `hga gsmap install` and the corresponding `hga gsmap check` / `hga gsmap run` commands. For the CLI, `hga --root /path/to/workspace gsmap …` uses that workspace for the plugin environment. Use the same root and Python version when installing and running. `start.py` uses the bundle's `results/` root. The upstream CPU PyTorch and [gsMap 1.73.8](https://pypi.org/project/gsMap/1.73.8/) are installed only when requested. Allow several GB of free disk space and package index access. The installer uses neither the tensorQTL nor the Scanpy environment.

Supply your own permitted spatial expression, GWAS summary statistics and [upstream gsMap 1.x reference files](https://yanglab.westlake.edu.cn/gsmap/document/software). Inspect `quick_mode --help` or, for a step-by-step run, `run_spatial_ldsc --help`. HGA forwards the arguments as provided; it does not infer genome build, LD ancestry or coordinate transforms. Use references that match your analysis, and set upstream `--workdir` explicitly. The installation check does not validate biological results or a complete tissue run. This is the official GWAS-based gsMap, not bgsmap.

## Plotting and public data lookup

See [Plotting and research workflows](PLOTS-AND-RESEARCH.md). For raw H5AD spatial coordinates in the wheel environment use the optional `spatial` extra. On any HGA core platform, a CSV/TSV with `spot,x,y` requires no extra package. This does not change the Linux-only HGA installer for running upstream gsMap.

## Optional human-reference tools

From the source bundle, `start.py research align-human …` and `start.py research cpic …` install their optional dependencies in the existing isolated HGA environment. With a wheel, use the `alignment` / `pgxindex` extras respectively. `annotate-vcf` runs locally without those extras. See [usage and input requirements](HUMAN-REFERENCE.md).

For local-first reference discovery, preview with `python start.py refs --question 'SMR and coloc'`. See [Reference manager](REFERENCE-MANAGER.en.md) for registered studies, download opt-in and caching.
