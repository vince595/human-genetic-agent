# Human Genetic Agent (HGA)

HGA runs local human statistical genetics workflows from registered study files. A CLI, MCP server and HTTP API share one planner. Each run records input hashes, tool versions, parameters and outputs for review.

**v0.3.0 · private research preview · not for clinical use**

[Download v0.3.0](https://github.com/vince595/human-genetic-agent/releases/tag/v0.3.0) · [Installation guide](docs/INSTALL.md) · [中文说明](docs/README.zh-CN.md) · [Changelog](CHANGELOG.md) · [Benchmarks](docs/benchmark-v022.md) · [Plotting & integration coverage](docs/PLOTS-AND-RESEARCH.md) · [Human-reference tools](docs/HUMAN-REFERENCE.md) · [Reference manager](docs/REFERENCE-MANAGER.md)

## Quick start

**New in v0.3.0** · [Rare variant burden tests](docs/BURDEN.md) from dosage matrices or indexed VCFs. Try both built-in models on 400 synthetic samples from the source directory.

```sh
python start.py demo --burden
python start.py run demo-burden-cc
```

The first command creates two studies and runs the quantitative example. The second runs a carrier test. Each should report two tested sets and one skipped set. To repeat the first analysis, run `python start.py run demo-burden`. Optional RVTESTS installation uses `python start.py fetch-tools --rvtests`.

### Standard GWAS and cis-QTL demo

Install Python **3.12** (recommended), download `HGA-0.3.0-source.zip` from the release and extract it. Run the following in the extracted `HGA/` directory:

```sh
python start.py
```

Use `py -3.12 start.py` on Windows or `python3.12 start.py` if your system does not provide a `python` command. The launcher creates an isolated environment and runs a **synthetic** example. It does not need R, Docker or a model API key. To install the CLI in an existing virtual environment, download the wheel instead:

```sh
python -m pip install ./human_genetic_agent-0.3.0-py3-none-any.whl
hga --root ./workspace demo
hga --root ./workspace list
```

| Platform | Getting started | Full genetics stack |
| --- | --- | --- |
| Linux x86-64 | Python 3.12; wheel or source bundle | Native pinned tools and R/coloc, or Docker Compose |
| Windows x86-64 | PowerShell and Python 3.12; wheel or source bundle | WSL2 Linux x86-64 or Docker Desktop in Linux-container mode |
| macOS Intel / Apple Silicon | Python 3.12; wheel or source bundle | Linux/amd64 Docker image; Apple Silicon requires x86-64 emulation. Prefer an x86-64 Linux host for large runs. |

This table describes installation paths, not certification of every external tool on every platform. The full Docker/Compose benchmark has not yet been verified end to end. Follow the [platform commands](docs/INSTALL.md) for native Linux, WSL2, Docker and a separate Python 3.13 single-cell environment. HGA is not published on PyPI.

## What v0.3.0 can do

| Workflow | Built-in actions | Scope |
| --- | --- | --- |
| Rare variant burden | `burden`, `rvtests` | Explicit variant sets with covariate-adjusted quantitative regression or unadjusted carrier Fisher tests. Optional RVTESTS CMC, Zeggini and exactCMC on indexed VCF intervals. [Inputs and models](docs/BURDEN.md) |
| GWAS and genotype preparation | `gwas`, `plink`, `gwaslab` | Summary QC, Manhattan/QQ plots, PLINK BED dosage export, COJO-format output; optional GWASLab Agent QC and marginal leads. PLINK 2 is also used by the benchmark. |
| Molecular QTL and harmonization | `cis_qtl`, `tensorqtl`, `align`, `convert` | Covariate-adjusted nominal cis-QTL, independent tensorQTL cross-check, sample and allele alignment, and exports for tensorQTL, SMR and coloc. Pair-level BH is not eGene FDR. No automated liftover. |
| Quantitative genetics | `grm`, `greml`, `cojo`, `sbayesr` | GCTA GRM, quantitative univariate GREML and COJO; GCTB SBayesR with matching LD. SBayesR smoke tests do not establish convergence or predictive utility. |
| QTL–GWAS integration | `smr`, `coloc` | BESD generation, SMR/HEIDI, and R `coloc.abf`. HEIDI is not proof of causality; coloc uses a single causal variant per trait in the region. Use harmonized regional statistics, not COJO lead-only results or SBayesR posterior effects. |
| Single-cell | `single_cell` | Scanpy/AnnData count QC and optional donor or donor-by-cell-type pseudobulk. Not a single-cell QTL mapper. |
| Public variant lookup | `clawbio` | Optional public GWAS lookup. With explicit opt-in, only the registered public rsID is sent to the lookup service. |
| Spatial GWAS | `hga gsmap install`, `hga gsmap check`, `hga gsmap run -- …` | Official gsMap 1.73.8 on Linux x86-64; optional, isolated CPU setup. User-supplied spatial, GWAS and reference inputs. Not bgsmap or a separate Skill/MCP action. |
| Research utilities | `gene_set_enrichment`, `annotation_qc`; local `hga research` | Offline GMT enrichment and local pre-annotated JSON counts; public NCBI human-gene/PubMed search only with explicit opt-in. |
| Figures | automatic regional plot; `spatial_plot` | GWAS/cis-QTL comparison with SMR/HEIDI and coloc evidence; official gsMap spatial LDSC maps. PNG, PDF and SVG. |
| Human reference utilities | `human_align`, `clinvar_annotate`; local `hga research cpic` | Short fragment to human interval, exact local ClinVar join for biallelic SNVs, and public guideline links only. |
| Direct upstream commands | `hga native gcta` and `hga native osca` | Pass official GCTA 1.95.4 and OSCA 1.22 flags directly. This interface does not add automated validation or an agent workflow for every flag. |

In addition to the three registered GCTA workflows, Windows-hosted Linux smoke tests ran sparse GRM, quantitative fastGWA, bivariate GREML, HE regression and PCA. **Binary fastGWA-GLMM timed out and is not validated.** OSCA smoke tests produced BOD, ORM, OREML, MOA and MOMENT outputs (240 synthetic samples and 400 features). These are functional checks, not independent scientific validation. The [benchmark notes](docs/benchmark-v022.md) distinguish numeric comparisons, public-data smoke tests and work not yet done.

## Connect an agent

- **CLI**: `hga` is the standalone program. Register a study, plan the steps, run them and verify the resulting manifest. The optional offline `hga ask` shortcut recognizes supported English and Chinese keywords; it is not an LLM.
- **Agent Skill**: [`human-genetic-agent`](skills/human-genetic-agent/SKILL.md) is the single Skill shipped here. Install the complete Skill folder in a compatible host if you want its workflow guidance. The Skill does not install HGA or dependencies. Run `hga list` for the live catalog of 22 actions. GWASLab Agent and ClawBio are optional integrations.
- **MCP**: the optional local stdio server exposes `list_studies`, `plan_study`, `prepare_references` and `run_study`. An MCP-compatible host provides the model and invokes registered operations. See the [installation guide](docs/INSTALL.md#agent-skill-mcp-and-http) for a configuration example.
- **HTTP**: the optional local API exposes `/catalog`, `/plan` and `/run`. This release does not include a hosted service or multi-user data governance.

## Work with your own data

Register `workspace/studies/<study-id>.json` and keep its inputs inside that workspace. To inspect a generated example and its execution contract:

```sh
hga --version
hga --root ./workspace plan demo
hga --root ./workspace run demo
hga --root ./workspace verify RUN_ID
```

`verify` rechecks recorded inputs, tool entries and outputs. A failed run is not an analysis result. Before running on research data, check genome build, reference population, sample IDs, effect-allele definitions and licenses. Keep participant-level and unpublished research data outside this repository. No third-party binaries or datasets ship in the release; pinned fetch commands download authorized examples and tools separately. No open-source license is granted by this private preview.
