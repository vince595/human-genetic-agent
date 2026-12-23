# Human Genetic Agent

**HGA 1.0.0** · [简体中文](docs/README.zh-CN.md) · [Installation](docs/INSTALL.md) · [Tool coverage](docs/UPSTREAM.md) · [Validation](docs/VALIDATION.md)

[![Core checks](https://github.com/vince595/human-genetic-agent/actions/workflows/test.yml/badge.svg)](https://github.com/vince595/human-genetic-agent/actions/workflows/test.yml) [![Native pipelines](https://github.com/vince595/human-genetic-agent/actions/workflows/native.yml/badge.svg)](https://github.com/vince595/human-genetic-agent/actions/workflows/native.yml)

Human Genetic Agent runs statistical genetics workflows in a local research workspace. Start with individual genotypes, molecular phenotypes or published GWAS statistics. A study file records the inputs and methods. The CLI, HTTP API and MCP server use the same plan and write a separate report and audit trail for each run.

## Choose an analysis

| Starting material | Research question | Methods |
| --- | --- | --- |
| Individual genotypes and phenotypes | Which variants or rare-variant sets are associated with a trait? | [REGENIE and SAIGE-GENE+](docs/PIPELINES.md), [GCTA fastGWA](docs/FASTGWA.md), [RVTESTS and burden tests](docs/BURDEN.en.md) |
| Multiple GWAS cohorts | Can effects be combined, and how heterogeneous are they? | [Fixed and random effects, METAL and PLINK 1.9](docs/META.md), [GWAMA](docs/GWAMA.md), [METASOFT](docs/METASOFT.md), [MR-MEGA for ancestry meta-regression](docs/UPSTREAM.md) |
| Genotypes or summary statistics | How much variation is heritable? Which signals remain after conditioning? | GCTA GREML, [LDSC](docs/SCORES.md), [GCTA COJO](docs/COJO.md), [GCTB Bayesian models](docs/BAYES.md) |
| Target genotypes and weights or discovery statistics | What is each participant’s weighted allele sum? | [PLINK 2, GCTB SBayesR and SBayesRC, PRS-CS](docs/PRS.md) |
| Genotypes and molecular phenotypes | Which local variants regulate a molecular trait? | Nominal cis-QTL mapping, tensorQTL cross-checks, [SMR/HEIDI and coloc](docs/PLOTS-AND-RESEARCH.md) |
| GWAS statistics and expression models | Is genetically predicted expression associated with a trait in one or several tissues? | [FUSION, S-PrediXcan and S-MultiXcan](docs/TWAS.md) |
| GWAS statistics and gene annotations | Which genes, pathways or quantitative gene properties carry association signal? | [MAGMA gene, gene-set and gene-property tests](docs/MAGMA.md) |
| Single-cell or spatial transcriptomes | Which cell populations or tissue locations show trait enrichment? | Scanpy, [MAGMA to scDRS](docs/SCORES.md), [gsMap and spatial figures](docs/PLOTS-AND-RESEARCH.md) |

## Run the examples

Use the current source tree for this revision. The package version remains `1.0.0`. Earlier release archives contain the code at their original tag.

~~~sh
git clone https://github.com/vince595/human-genetic-agent.git
cd human-genetic-agent
python -m venv .venv
source .venv/bin/activate  # Windows PowerShell uses .venv\Scripts\Activate.ps1
python -m pip install .
hga --root workspace demo
hga --root workspace run demo-meta
~~~

Use Python 3.12. The first example aligns synthetic GWAS and cis-QTL effects. The second compares fixed and random effects across two synthetic cohorts, checks allele orientation and produces Manhattan and Q–Q plots. Neither example needs an external genetics executable. Open `workspace/runs/<run-id>/report.html` or `report.zh-CN.html`. For a managed environment, `python start.py` runs the first example under `results/`.

## Run a study

Save a JSON configuration under `workspace/studies/`. For example, [this COJO study](docs/COJO.md) uses GWAS summary statistics and an ancestry-matched PLINK reference. The example study ID is `conditional`.

~~~sh
hga --root workspace refs --study conditional
hga --root workspace plan conditional
hga --root workspace run conditional
hga --root workspace verify RUN_ID
~~~

Replace `RUN_ID` with the ID returned by `run`. [Reference discovery](docs/REFERENCE-MANAGER.en.md) checks declared files, local indexes and the verified cache. Add `--download` to `refs` for eligible public assets. Supply study-specific LD, prediction weights and controlled data locally. `plan` lists prerequisites and blockers. Runtime checks examine data values and outputs. `verify` compares file hashes with the saved manifest.

## Software coverage

HGA provides method-specific workflows and access to the installed programs’ own command lines. For example, GCTA supports relationship matrices, mixed-model association and conditional analysis. GCTB can estimate genetic architecture, fit polygenic weights and run fine-mapping. See the [software and model index](docs/UPSTREAM.md) for entry points, examples and validation boundaries.

~~~sh
hga list
hga schema
hga tools gctb
hga native gcta -- --bfile cohort --make-grm --out cohort_grm
~~~

<details>
<summary>Registered actions by analysis stage</summary>

| Stage | Action IDs |
| --- | --- |
| Genotype preparation and annotation | `plink`, `grm`, `vep`, `functional_masks` |
| Cohort association | `regenie`, `fastgwa`, `saige_gene`, `rvtests`, `burden` |
| Summary QC and meta-analysis | `gwas`, `gwaslab`, `meta_ivw`, `meta_random`, `metal`, `plink_meta`, `gwama`, `metasoft` |
| Genetic architecture and signals | `greml`, `ldsc`, `cojo`, `bayes`, `sbayes`, `sbayesr`, `sbayesrc` |
| Polygenic scoring | `prs_score`, `prs_sbayesr`, `prs_sbayesrc`, `prs_cs` |
| Molecular QTL and colocalization | `cis_qtl`, `tensorqtl`, `align`, `convert`, `smr`, `coloc` |
| TWAS | `fusion`, `spredixcan`, `smultixcan` |
| Gene and pathway tests | `magma`, `magma_sets`, `magma_property`, `gene_set_enrichment` |
| Cell and spatial analysis | `single_cell`, `scdrs`, `spatial_plot` |
| [Human reference and evidence](docs/HUMAN-REFERENCE.md) | `annotation_qc`, `human_align`, `clinvar_annotate`, `clawbio` |
| Locally defined tool sequences | `upstream` |

</details>

## Assistant integration and reproducibility

Install the [agent instructions](skills/human-genetic-agent/SKILL.md) in your host and follow the [MCP or HTTP setup](docs/INSTALL.md). MCP exposes `list_studies`, `prepare_references`, `plan_study` and `run_study`. An assistant selects registered actions by study ID. Direct command arguments stay local. `hga ask` proposes a plan in English or Chinese without running it.

Review the [validation matrix](docs/VALIDATION.md) and [public-data benchmarks](docs/BENCHMARK.md) before interpreting results. Record the Git commit alongside the package version. Keep genotypes, individual scores, logs and manifests in a controlled workspace. **For research use only.**
