# Human Genetic Agent

**HGA 1.0.0** · [简体中文](docs/README.zh-CN.md) · [Download](https://github.com/vince595/human-genetic-agent/releases/tag/v1.0.0) · [Installation](docs/INSTALL.md) · [Validation](docs/VALIDATION.md)

[![Core checks](https://github.com/vince595/human-genetic-agent/actions/workflows/test.yml/badge.svg)](https://github.com/vince595/human-genetic-agent/actions/workflows/test.yml) [![Native pipelines](https://github.com/vince595/human-genetic-agent/actions/workflows/native.yml/badge.svg)](https://github.com/vince595/human-genetic-agent/actions/workflows/native.yml)

HGA runs **human statistical genetics studies** from a local workspace. Starting with genotypes, molecular phenotypes or summary statistics, you can map cis-QTLs, estimate SNP heritability, resolve association signals, compare GWAS with QTL evidence, or place a trait in a cellular or spatial context. The CLI and assistant interfaces use the same study definition and analysis code.

## How a study runs

1. **Choose a question and register the inputs.** A study is a JSON file under `studies/`. Specify the actions, data, genome build and, when LD is required, reference ancestry. HGA works out prerequisite steps: selecting `coloc` also schedules GWAS QC, nominal cis-QTL mapping, allele alignment and format conversion.
2. **Check before computing.** `refs` checks declared paths and local references first. With download enabled, it fetches and caches eligible public assets after checksum verification. It will not substitute a teaching panel for research LD. `plan` lists the steps, missing files and unavailable tools. Data-level checks run during analysis.
3. **Run and inspect.** `run` executes the selected workflow in a new run directory. Read the bilingual Markdown or HTML report alongside the result tables, figures and logs. `verify` checks inputs, programs, configuration and outputs against the manifest; it detects drift, not biological validity.

## Choose an analysis

The **28 registered study actions** below can be used in the study’s `tasks` list. Choose the branch that answers your question; there is no need to run all actions.

| Research task | Actions and methods | What you get |
| --- | --- | --- |
| Prepare GWAS and genotype data | `gwas`, `gwaslab`, `plink` | QC GWAS summaries, inspect Manhattan and Q–Q plots, export COJO-format statistics and optionally identify lead variants with GWASLab Agent. Convert PLINK BED/BIM/FAM to effect-allele dosages. |
| Map molecular traits and harmonize evidence | `cis_qtl`, `tensorqtl`, `align`, `convert` | Fit covariate-adjusted nominal cis-QTLs and cross-check estimates with tensorQTL. Match variants, orient QTL effects to the GWAS allele and record exclusions. Export SMR query, coloc and tensorQTL inputs. |
| Measure relatedness and estimate SNP heritability | `grm`, `greml` · **GCTA** | Build a genomic relationship matrix from cohort genotypes; fit quantitative-trait GREML with an optional covariate file and report the SNP heritability estimate and standard error. |
| Resolve signals and estimate joint effects | `cojo` · **GCTA**; `sbayesr` · **GCTB** | COJO performs stepwise conditional and joint selection on GWAS summaries with matched LD. SBayesR estimates posterior SNP effects using GWAS summaries and a compatible GCTB LD matrix. |
| Estimate genetic architecture from GWAS summaries | `ldsc` · **LDSC** | Estimate observed-scale SNP heritability for one trait or genetic correlation between two traits using munged genome-wide summaries, matched LD scores and regression weights. |
| Compare GWAS and molecular signals at a locus | `smr`, `coloc` · **SMR/HEIDI, R coloc** | Build BESD from the aligned QTL table, test SMR association and HEIDI heterogeneity, or estimate H0–H4 posteriors with `coloc.abf`. Regional plots put both tracks on a shared position axis. Neither method proves mediation. |
| Run cohort-scale association | `regenie`, `saige_gene` | Run two-step REGENIE for individual variants or supplied sets, or use a supplied sparse GRM and variant groups for SAIGE-GENE+. |
| Annotate variants and test rare-variant sets | `vep`, `functional_masks`, `burden`, `rvtests` | Use offline VEP with optional LOFTEE or build masks from existing CSQ annotations. Test explicit sets with linear burden regression or carrier Fisher, or use RVTESTS for CMC, Zeggini, exactCMC, SKAT and SKAT-O. |
| Analyze cells and spatial tissue | `single_cell`, `scdrs`, `spatial_plot` · **Scanpy, scDRS, gsMap** | QC single-cell counts and optionally aggregate by donor or donor × cell type; score cells and test groups against a supplied trait gene set; map existing gsMap spatial LDSC results onto tissue coordinates. |
| Review gene and variant evidence | `gene_set_enrichment`, `annotation_qc`, `human_align`, `clinvar_annotate`, `clawbio` | Test local GMT sets against a supplied background; summarize pre-annotated Nirvana JSON; align a short human sequence within one reference window; match biallelic SNVs to same-build ClinVar; optionally look up a public rsID. |

**Registered workflows and upstream tools are distinct.** Operators can pass explicit options to GCTA and **OSCA** with `hga native gcta -- …` and `hga native osca -- …`. For example, OSCA supports converting an expression matrix to BOD through its own CLI. HGA registers GRM, GREML and COJO for GCTA, and SBayesR for GCTB; other upstream methods are not registered HGA workflows. The separate `hga gsmap` launcher runs official GWAS-based gsMap 1.x on supported Linux systems. `spatial_plot` only needs existing outputs and coordinates.

## Try it locally

Download `HGA-1.0.0-source.zip`, check its SHA-256 and extract it. Run from the `HGA/` directory with Python 3.12; on Windows, `py -3.12` can replace `python`.

~~~sh
python start.py
python start.py list
python start.py plan demo-gcta
~~~

The first command runs a synthetic GWAS and cis-QTL example, including allele harmonization and format conversion. It uses 240 fictional donors and 1,000 variants, with no model key, R or Docker required. Open `results/runs/<run-id>/report.html`. The `demo-gcta` plan shows where GRM → GREML and GWAS QC → COJO branch off. Once GCTA is configured, run `python start.py run demo-gcta`.

For your own data, save a study JSON under `<workspace>/studies/` and keep paths relative to that workspace. Use `hga schema` for the schema. For example, save `height.json` with `{"tasks":["gwas"],"build":"GRCh38","summary":"data/height.tsv"}`. The summary needs `SNP CHR POS EA NEA EAF BETA SE P N`, with effects on the stated EA scale.

~~~sh
hga --root ./workspace refs --study height
hga --root ./workspace plan height
hga --root ./workspace run height
hga --root ./workspace verify RUN_ID
~~~

Replace `RUN_ID` with the returned identifier. `start.py` uses the bundle’s `results/` directory; the installed CLI uses the root you select. The core runs on Linux, Windows and macOS. For external genetics backends, prefer native Linux x86-64; the [installation guide](docs/INSTALL.md) covers wheel installation, WSL2 and Docker. Keep Scanpy and tensorQTL in separate environments.

## Reference files, figures and assistant access

- **Reference files:** `python start.py refs --question "SMR and coloc"` previews requirements. Add `--download --budget-mib 512` to `refs --study STUDY` to fetch eligible missing assets. Verified files are reused across runs. Supply restricted data, production LD panels and other non-catalogued resources yourself. See the [reference guide](docs/REFERENCE-MANAGER.en.md).
- **Figures:** export Manhattan and Q–Q, cis-QTL, SMR/coloc regional and gsMap spatial figures as PNG, PDF and SVG. `plot-region` and `plot-spatial` redraw existing results without rerunning the analysis. See the [figures and research guide](docs/PLOTS-AND-RESEARCH.md).
- **Assistant access:** one [Agent Skill](skills/human-genetic-agent/SKILL.md) describes how to use the local MCP tools `list_studies`, `prepare_references`, `plan_study` and `run_study`. Start the server with `python start.py mcp`. The local HTTP API exposes `/catalog`, `/plan` and `/run`. `ask` proposes a plan from Chinese or English keywords; it does not execute it.
- **Public lookups:** NCBI Gene/PubMed lookups and the CPIC guideline index are separate helpers. See [research utilities](docs/PLOTS-AND-RESEARCH.md) and [human reference tools](docs/HUMAN-REFERENCE.md). They do not provide patient-specific advice.

## Guides and validation

[Installation and MCP](docs/INSTALL.md) · [Cohort pipelines and functional masks](docs/PIPELINES.md) · [Rare-variant tests](docs/BURDEN.en.md) · [LDSC and scDRS](docs/SCORES.md) · [Release validation](docs/VALIDATION.md) · [Development benchmark](docs/BENCHMARK.md)

Release checks distinguish cross-platform core from optional native pipelines. GEUVADIS and PBMC3k development benchmarks check numerical agreement and count/QC handling, respectively. They do not validate disease associations, SBayesR convergence or a full real-tissue gsMap analysis.

**Research use only.** Keep participant data and potentially identifying outputs in an access-controlled workspace. Standard release assets do not bundle external genetics executables or study datasets. Upstream licenses and access terms apply.
