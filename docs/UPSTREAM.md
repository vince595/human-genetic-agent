# Software coverage and native workflows

[Home](../README.md) · [中文首页](README.zh-CN.md) · [Validation](VALIDATION.md)

## Choose the interface

| Interface | Who supplies the options? | What HGA verifies |
| --- | --- | --- |
| Method-specific actions such as `cojo`, `meta_random` or `fusion` | A study JSON selects method parameters. HGA constructs commands. | Required inputs, declared metadata, method-specific data and output checks. Review the linked guides for individual limits. |
| `upstream` action | The local operator registers a sequence of complete argument lists. CLI, HTTP and MCP callers select the study. | Declared files, executable or driver fingerprints, exit status and nonempty named outputs. Inspect the logs and model diagnostics yourself. |
| `hga native TOOL -- …` | Local terminal users supply the program's own arguments, including flags newer than this index. | Resolves the launcher and returns its exit code. Outputs follow the program’s working directory and overwrite rules. There is no HGA run manifest in this mode. |

`hga tools` lists entry points and environment settings. `hga tools gcta` narrows the index to one program. The index describes capabilities, not installation status. A working installation, appropriate upstream version, licenses and method-specific resources are required. The examples below assume Linux x86-64. The optional small Windows guest runner is limited to GCTA and OSCA with a job directory. It changes output paths and is intended only for small tests.

**中文说明**　先按研究问题选择专用任务。需要其他模型或高级参数时，使用 `hga native` 直接调用已安装程序，或将命令登记为 `upstream` 供 Agent 调用。两种方式沿用上游程序的选项。原生流程只检查程序状态和声明的文件，不会为每个选项自动生成统计解释。R 或 Python 包需要本地驱动脚本才能调用专用任务以外的 API。

## GCTA

The [GCTA manual](https://yanglab.westlake.edu.cn/software/gcta/) and [source](https://github.com/jianyangqt/gcta) describe the options for each release. HGA locates `gcta64` through `HGA_GCTA64`, the managed tools directory or PATH.

| Question | Structured route | Additional native model families |
| --- | --- | --- |
| Relatedness and population structure | `grm` | GRM construction in parts, sparse GRM, relatedness filters, PCA, X chromosome and LD calculations |
| Variance components | `greml` for one quantitative trait | Multiple GRMs, GREML-LDMS, bivariate GREML, G×E, dominance, BLUP and HE regression |
| Variant association | [`fastgwa`](FASTGWA.md) for quantitative or binary traits | MLMA, MLMA-LOCO, fastGWA-GE and model reuse |
| Independent signals | [`cojo`](COJO.md) with selection, conditional and joint modes | mtCOJO, GSMR and cross-trait analyses with their own study lists and assumptions |
| Gene and set tests | Native options | fastBAT, mBAT-combo and ACAT-V |
| Design checks | Native options | Simulation of quantitative and case-control phenotypes, LD scores and LD-based marker selection |

~~~sh
hga native gcta -- --bfile training --make-grm --out training_grm
hga native gcta -- --grm training_grm --pca 10 --out training_pcs
hga native gcta -- --grm training_grm --pheno traits.txt --reml-bivar 1 2 --out paired
hga native gcta -- --bfile training --mlma-loco --pheno trait.txt --out assoc
~~~

## GCTB

Consult the [GCTB manual and references](https://gctbhub.cloud.edu.au/software/gctb/) for the installed version. The Linux installer pins GCTB 2.5.5. Override the binary with `HGA_GCTB`.

| Input and objective | Structured route | Full command examples or option families |
| --- | --- | --- |
| Individual phenotypes and genotypes | [`bayes`](BAYES.md) | `--bayes B/C/S/N/NS/R`, MCMC, window, mixture and prior settings |
| Summary statistics and LD | [`sbayes` or `sbayesr`](BAYES.md) | `--sbayes C/S/R`, single or multiple LD matrices and model-specific options |
| SNP annotations and eigen LD | [`sbayesrc`](PRS.md) | `--impute-summary` and `--sbayes RC`, blockwise processing |
| Independent target cohort | [`prs_sbayesr` and `prs_sbayesrc`](PRS.md) | Estimate weights with GCTB and project with PLINK 2. Existing effects can use `prs_score`. |
| LD construction | Regional full LD in `sbayesr` | Full, sparse, shrunk, block and eigen LD generation, splitting and merging |
| Genome-wide fine-mapping | Native options | `--gwfm RC`, `--cs`, posterior inclusion probabilities, credible sets and power calculations |

~~~sh
hga native gctb -- --bfile ldRef --make-block-ldm --block-info blocks.pos --out ldm
hga native gctb -- --ldm ldm --gwas-summary trait.ma --make-ldm-eigen --out matched_ldm
hga native gctb -- --gwfm RC --ldm-eigen matched_ldm --gwas-summary trait.ma --annot annot.txt --gene-map gene_map.txt --out fine
~~~

Use the LD resource appropriate for each analysis. A blockwise full LD directory, eigen panel and single `.ldm.sparse` prefix are different objects. Check allele alignment, ancestry, genome build, memory requirements, chain convergence and reference overlap.

## Other entry points

All names in this table work with `hga tools NAME`. Programs installed as scripts use trusted local files and their configured interpreters. For command-line packages, unlisted options are passed through in the original order.

| Area | Native entry points | Examples and primary documentation |
| --- | --- | --- |
| Genotypes | `plink`, `plink2` | [PLINK 1.9](https://www.cog-genomics.org/plink/1.9/), [PLINK 2](https://www.cog-genomics.org/plink/2.0/). Conversion, missingness, relatedness, pruning, association, clumping and scoring. |
| Annotation and association | `vep`, `regenie`, `rvtests`, `saige-grm`, `saige-null`, `saige-test` | [VEP](https://www.ensembl.org/info/docs/tools/vep/script/index.html), [REGENIE](https://rgcgithub.github.io/regenie/), [RVTESTS](https://github.com/zhanxw/rvtests), [SAIGE](https://saigegit.github.io/SAIGE-doc/). See [cohort workflows](PIPELINES.md). |
| GWAS synthesis | `metal`, `gwama`, `metasoft`, `mrmega` | [METAL](https://github.com/statgen/METAL), [GWAMA](https://manpages.debian.org/trixie/gwama/GWAMA.1.en.html), [METASOFT](https://hanlab-snu.github.io/METASOFT/), [MR-MEGA](https://genomics.ut.ee/en/tools). MR-MEGA supports ancestry-related meta-regression. |
| Summary QC and LD | `gwaslab-agent`, `munge`, `ldsc-annot`, `ldsc` | [GWASLab](https://github.com/Cloufield/gwaslab), [LDSC](https://github.com/bulik/ldsc). Summary preparation, partitioned heritability and genetic correlation. |
| Polygenic prediction | `prsice`, `prsice-r`, `prscs`, `prscsx` | [PRSice-2](https://choishingwan.github.io/PRSice/), [PRS-CS](https://github.com/getian107/PRScs), [PRS-CSx](https://github.com/getian107/PRScsx). Supply independent validation data for tuning and performance estimation. |
| QTL and functional interpretation | `osca`, `tensorqtl`, `smr`, `coloc` | [OSCA](https://yanglab.westlake.edu.cn/software/osca/), [tensorQTL](https://github.com/broadinstitute/tensorqtl), [SMR](https://yanglab.westlake.edu.cn/software/smr/), [coloc](https://chr1swallace.github.io/coloc/). OSCA supports omics relationship matrices, OREML and MOMENT. |
| Expression models | `fusion-weights`, `fusion`, `fusion-post`, `predixcan`, `spredixcan`, `multixcan`, `smultixcan` | [FUSION](https://gusevlab.org/projects/fusion/), [MetaXcan](https://github.com/hakyimlab/MetaXcan). For scripts that locate helpers by working directory, use the installation directory as `--job-dir` with absolute paths, or select the structured [TWAS](TWAS.md) route. |
| Genes, cells and space | `magma`, `scdrs`, `scanpy`, `gsmap` | [MAGMA](https://github.com/cadeleeuw/MAGMA), [scDRS](https://martinjzhang.github.io/scDRS/reference_cli.html), [Scanpy](https://scanpy.readthedocs.io/), [gsMap](https://yanglab.westlake.edu.cn/gsmap/). |
| Public evidence | `clawbio` | Use only approved public identifiers. Check the upstream tool's network behavior. |

`coloc` and `scanpy` are libraries. The built-in `coloc.abf` and Scanpy QC routes work as described in the study guides. For other package APIs, set `HGA_COLOC_SCRIPT` or `HGA_SCANPY_SCRIPT` to an operator-written driver and pass its arguments. The driver determines which functions it calls. HGA does not generate a wrapper for every library function.

## Register a complete tool sequence

Save the following as `workspace/studies/pca.json` with your local PLINK files under `workspace/training/`. This example fits a GRM once and uses it to compute principal components in the same run.

~~~json
{
  "tasks": ["upstream"],
  "build": "GRCh38",
  "native_inputs": {
    "geno": {"path": "training/cohort", "suffixes": [".bed", ".bim", ".fam"]}
  },
  "native_steps": [
    {
      "tool": "gcta",
      "args": ["--bfile", "{geno}", "--make-grm", "--out", "relatedness"],
      "outputs": ["relatedness.grm.id", "relatedness.grm.bin", "relatedness.grm.N.bin"]
    },
    {
      "tool": "gcta",
      "args": ["--grm", "relatedness", "--pca", "10", "--out", "pcs"],
      "outputs": ["pcs.eigenval", "pcs.eigenvec"]
    }
  ]
}
~~~

~~~sh
hga --root workspace refs --study pca
hga --root workspace plan pca
hga --root workspace run pca --tasks upstream
~~~

- Declare each file by its workspace-relative `path`. Use `suffixes` for a prefix or `members` for a directory, for example `{"path":"panel","members":["index.tsv","chr1/weights.h5"]}`. List every consumed file. Only declared members are hashed.
- Reference inputs by `{name}`, including inside an option such as `--ref_dir={panel}`. Use relative output filenames. Commands share the run’s `upstream/` directory. Each step must produce new, nonempty files. HGA records arguments, logs and file hashes in the run.
- Keep `upstream` in its own study. The study and any referenced scripts, models, plugins or control files are trusted executable configuration. A native tool can access local files or the network with the operator’s permissions. This interface provides no process sandbox. Review it before enabling assistant access. Never pass secrets in command arguments.
- MCP and HTTP accept only study IDs and registered actions. To change a command, edit the local study. Use `hga native --job-dir DIR TOOL -- ...` locally for interactive options, unrestricted working directories or commands with no file output.
