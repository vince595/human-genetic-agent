# Human Genetic Agent

**HGA 1.0.0** · [简体中文](docs/README.zh-CN.md) · [Download](https://github.com/vince595/human-genetic-agent/releases/tag/v1.0.0)

[![Core checks](https://github.com/vince595/human-genetic-agent/actions/workflows/test.yml/badge.svg)](https://github.com/vince595/human-genetic-agent/actions/workflows/test.yml) [![Native pipelines](https://github.com/vince595/human-genetic-agent/actions/workflows/native.yml/badge.svg)](https://github.com/vince595/human-genetic-agent/actions/workflows/native.yml)

Human Genetic Agent (HGA) is a local research toolkit for human statistical genetics. It connects cohort association, molecular QTL mapping, GWAS interpretation, and single-cell and spatial analysis. Run the same registered workflows from the command line or a connected AI assistant, and review the results in bilingual reports with a run manifest.

## Workflow

**Register a study → check inputs and references → run the analysis → review and verify the results.**

A study JSON declares the data, genome build and selected analyses. `refs` checks local resources first and can download and cache approved public files on request. `plan` shows prerequisite steps and missing dependencies before execution. A completed `run` writes results, figures, logs and reports to a separate run directory; `verify` checks the files against the manifest.

## Analysis capabilities

| Stage | Methods and outputs | Registered actions |
| --- | --- | --- |
| **Pre-GWAS · data preparation** | Convert PLINK genotypes to effect-allele dosages; build a GCTA genomic relationship matrix (GRM); annotate variants with offline VEP and optional LOFTEE, or build masks from existing annotations. | `plink`, `grm`, `vep`, `functional_masks` |
| **GWAS · cohort association** | Run two-step REGENIE for single variants or sets. For rare-variant sets, use SAIGE-GENE+ with a supplied sparse GRM, HGA burden tests or RVTESTS burden and kernel tests. | `regenie`, `saige_gene`, `burden`, `rvtests` |
| **Molecular QTL** | Map covariate-adjusted nominal cis-QTLs and cross-check with tensorQTL. Align QTL and GWAS effect alleles and convert inputs for follow-up analyses. | `cis_qtl`, `tensorqtl`, `align`, `convert` |
| **Post-GWAS · summary statistics** | Check existing GWAS summaries and generate Manhattan and Q–Q plots, COJO-ready tables and optional GWASLab lead-variant tables. | `gwas`, `gwaslab` |
| **Genetic architecture** | Estimate SNP heritability from an individual-level GRM and phenotype with **GCTA-GREML**, or estimate SNP heritability or cross-trait genetic correlation from GWAS summaries with **LDSC**. | `greml`, `ldsc` |
| **Post-GWAS · signal resolution** | Use matched LD to select conditional signals with **GCTA-COJO** or estimate posterior SNP effects with **GCTB-SBayesR**. | `cojo`, `sbayesr` |
| **GWAS–QTL integration** | Run SMR/HEIDI and R coloc.abf; compare regional GWAS and QTL signals and export figures in PNG, PDF and SVG. | `smr`, `coloc` |
| **Single-cell and spatial** | Use Scanpy for QC and donor-level pseudobulk, scDRS for trait-associated cell scoring, and spatial plots for existing gsMap results. | `single_cell`, `scdrs`, `spatial_plot` |
| **Research evidence** | Run local GMT enrichment, summarize pre-annotated Nirvana JSON, align a short human sequence to a specified reference window, match SNVs to ClinVar, or opt in to a public rsID lookup. | `gene_set_enrichment`, `annotation_qc`, `human_align`, `clinvar_annotate`, `clawbio` |

The 28 actions are selectable branches, not a fixed pipeline. Existing GWAS summaries can go straight to post-GWAS analysis; cis-QTL can run on its own. HGA also supports direct GCTA and OSCA commands and a separate launcher for official GWAS-based gsMap. These upstream commands are distinct from registered workflows; see [installation and backends](docs/INSTALL.md).

## Quick start

Download `HGA-1.0.0-source.zip` from the release page, verify its SHA-256, and extract it. From `HGA/`, run with Python 3.12 (Windows: `py -3.12` may replace `python`):

~~~sh
python start.py
python start.py list
python start.py plan demo-gcta
~~~

The first command runs a synthetic GWAS/QTL example without R, Docker or a model key. Open `results/runs/<run-id>/report.html`. The GCTA example is a separate plan; install the backend before running it.

For your own data, put a study JSON in `<workspace>/studies/`. Use `hga schema` for available fields. With the installed CLI:

~~~sh
hga --root ./workspace refs --study STUDY
hga --root ./workspace plan STUDY
hga --root ./workspace run STUDY
hga --root ./workspace verify RUN_ID
~~~

Replace `STUDY` and `RUN_ID` with your study and run IDs. The source launcher uses `results/` instead of a custom workspace. Core features run on Linux, macOS and Windows; external backends have separate requirements.

**Assistant access.** Install the [Agent Skill](skills/human-genetic-agent/SKILL.md) in your host and start local MCP with `python start.py mcp`. It exposes `list_studies`, `prepare_references`, `plan_study` and `run_study`. A loopback HTTP API is also available. The offline `ask` command proposes a plan from English or Chinese keywords without executing it.

## Documentation

| Topic | Guides |
| --- | --- |
| Setup | [Installation, platforms and MCP](docs/INSTALL.md) |
| Inputs | [Reference discovery, downloads and caching](docs/REFERENCE-MANAGER.en.md) |
| Analysis and outputs | [Cohort workflows](docs/PIPELINES.md) · [LDSC and scDRS](docs/SCORES.md) · [Figures and research utilities](docs/PLOTS-AND-RESEARCH.md) · [Human reference tools](docs/HUMAN-REFERENCE.md) |
| Verification | [Release checks](docs/VALIDATION.md) · [Development benchmarks](docs/BENCHMARK.md) |

**Research use only.** Keep participant-level inputs and identifying outputs in an access-controlled workspace. Software checks do not establish clinical or biological validity.
