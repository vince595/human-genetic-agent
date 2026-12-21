# Human Genetic Agent

**HGA 1.0.0** · [简体中文](docs/README.zh-CN.md) · [Download](https://github.com/vince595/human-genetic-agent/releases/tag/v1.0.0) · [Installation](docs/INSTALL.md) · [Validation](docs/VALIDATION.md)

[![Core checks](https://github.com/vince595/human-genetic-agent/actions/workflows/test.yml/badge.svg)](https://github.com/vince595/human-genetic-agent/actions/workflows/test.yml) [![Native pipelines](https://github.com/vince595/human-genetic-agent/actions/workflows/native.yml/badge.svg)](https://github.com/vince595/human-genetic-agent/actions/workflows/native.yml)

Run human statistical genetics workflows locally from the terminal or an AI assistant. Define a study once, check its inputs, then run the same registered analysis through the CLI, MCP or HTTP. Each completed run includes bilingual reports and a record of the data, tools and settings used.

**Research use only.** Keep participant data, logs, model files and small cell counts in an access-controlled workspace. HGA does not provide clinical interpretation.

## Run your first study

Download `HGA-1.0.0-source.zip` from the release above, check its SHA-256, then extract it and open a terminal in `HGA/`. Use Python 3.12. On Windows, `py -3.12` can replace `python`.

~~~sh
python start.py --version
python start.py demo --burden
python start.py plan demo-burden-cc
python start.py run demo-burden-cc
~~~

The launcher installs dependencies in a project-local environment on first use. No model key, Docker or R is needed for these commands. The example creates 400 fictional participants. The first run fits quantitative regression. The second tests carrier counts with Fisher’s exact test. Both should return **two tested sets and one skipped set**.

Look under `results/runs/<run-id>/`. Repeat the first analysis with `python start.py run demo-burden`. Running `python start.py` without arguments creates or reruns a separate GWAS and cis-QTL example.

## Choose a workflow

| Research question | Registered actions | Main inputs and scope |
| --- | --- | --- |
| Do rare variants aggregate by gene? | `burden`, `rvtests` | Dosage and explicit memberships, or indexed VCF intervals. Linear, Fisher, CMC, Zeggini, exactCMC, SKAT and SKAT-O. |
| Which variants qualify? | `vep`, `functional_masks` | Offline VEP and optional LOFTEE, or existing CSQ annotations. Build masks and pass them to burden regression. |
| How do I model large or related cohorts? | `regenie`, `saige_gene` | REGENIE prediction and association, or SAIGE-GENE+ with a supplied sparse GRM and grouped variants. |
| What do GWAS summaries tell us? | `gwas`, `gwaslab`, `ldsc` | QC, plots and COJO export. LDSC takes munged summaries and matched LD scores for h² or genetic correlation. |
| Are molecular traits associated with nearby variants? | `plink`, `cis_qtl`, `tensorqtl`, `align`, `convert` | BED export, nominal cis tests, numerical cross-checks, allele alignment and interoperable tables. |
| Do QTL and GWAS signals overlap? | `smr`, `coloc` | SMR/HEIDI, regional coloc.abf and evidence plots. Neither establishes mediation. |
| What is the genetic architecture? | `grm`, `greml`, `cojo`, `sbayesr` | GCTA and GCTB using cohort genotypes or ancestry-matched LD resources. |
| Which cells show disease relevance? | `single_cell`, `scdrs`, `spatial_plot` | Scanpy QC and pseudobulk, human scDRS scores and group tests, and plots of existing gsMap results. |
| What evidence is available locally? | `gene_set_enrichment`, `annotation_qc`, `human_align`, `clinvar_annotate`, `clawbio` | GMT enrichment, annotation counts, local reference alignment, ClinVar matching and optional public rsID lookup. |

## Register, plan, run, verify

Use `hga schema` to print the study JSON Schema for editors and local validation. The source launcher uses `results/`. An installed CLI uses the root specified **before** the subcommand. Do not mix the two roots inadvertently. Save this example as `workspace/studies/height.json`.

~~~json
{
  "tasks": ["gwas"],
  "build": "GRCh38",
  "summary": "data/height.tsv"
}
~~~

The summary needs `SNP CHR POS EA NEA EAF BETA SE P N`. Use one biallelic autosomal SNV per ID. Only provide effects on the declared EA scale. Study paths are relative to the workspace.

~~~sh
hga --root ./workspace list
hga --root ./workspace refs --study height
hga --root ./workspace plan height
hga --root ./workspace run height
hga --root ./workspace verify RUN_ID
~~~

`plan` checks registration, paths and dependencies. Analysis-specific data checks run during execution. Replace `RUN_ID` with the returned identifier. `verify` detects drift in recorded inputs, programs, configuration and outputs. It does not establish scientific validity.

## Connect an assistant

The [Agent Skill](skills/human-genetic-agent/SKILL.md) teaches a host how to use HGA. Start the local stdio server with `python start.py mcp` or use the [MCP configuration](docs/INSTALL.md#agent-skill-mcp-and-http). `ask` is an offline keyword planner. It never executes an analysis.

| MCP | CLI | Purpose |
| --- | --- | --- |
| `list_studies` | `list` | Inspect registered studies and actions |
| `prepare_references` | `refs` | Locate references and optionally fetch approved assets |
| `plan_study` | `plan` | Review dependencies and blockers |
| `run_study` | `run` | Execute an authorized subset and return aggregate metrics |

The local HTTP API exposes `/catalog`, `/plan` and `/run`. Keep it on loopback. Only the operator should configure executables and trusted resources. Treat data files as untrusted input. Review aggregate results before sharing them with a remote model.

## Read a run

~~~text
runs/<study>-<id>/
  report.md            report.zh-CN.md
  report.html          report.zh-CN.html
  manifest.json
  *.tsv                *.log
  *.png                *.svg                *.pdf
~~~

Open the HTML report locally alongside its figures. Each successful run contains Methods, Results, limitations, a file index and replay commands. Tables, figures and logs depend on the workflow. Keep the manifest with the outputs. Failed runs preserve diagnostics and should be excluded from interpretation.

## Documentation

| English | 简体中文 |
| --- | --- |
| [Installation and MCP](docs/INSTALL.md) | [安装与 MCP](docs/INSTALL.zh-CN.md) |
| [Rare variants and SKAT-O](docs/BURDEN.en.md) | [罕见变异与 SKAT-O](docs/BURDEN.md) |
| [REGENIE, SAIGE-GENE+, VEP and masks](docs/PIPELINES.md) | [队列关联、VEP 与掩码](docs/PIPELINES.zh-CN.md) |
| [LDSC and scDRS](docs/SCORES.md) | [LDSC 与 scDRS](docs/SCORES.zh-CN.md) |
| [Local reference catalog](docs/REFERENCE-MANAGER.en.md) | [参考资源管理](docs/REFERENCE-MANAGER.md) |
| [Figures and enrichment](docs/PLOTS-AND-RESEARCH.md) | [图表与富集](docs/PLOTS-AND-RESEARCH.zh-CN.md) |
| [Human reference tools](docs/HUMAN-REFERENCE.md) | [人类参考工具](docs/HUMAN-REFERENCE.zh-CN.md) |
| [Validation and reproducibility](docs/VALIDATION.md) | [验证范围与复现](docs/VALIDATION.zh-CN.md) |

HGA is distributed via private GitHub Releases. Third-party software, databases and their terms remain separate. No datasets, clinical services or third-party executables are bundled with the standard release.
