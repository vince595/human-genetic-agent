# Validation and scope

[中文](VALIDATION.zh-CN.md) · [Home](../README.md)

[Core and RVTESTS checks](https://github.com/vince595/human-genetic-agent/actions/workflows/test.yml) · [Native pipelines](https://github.com/vince595/human-genetic-agent/actions/workflows/native.yml)

## Release checks

| Component | What is checked | Boundary |
| --- | --- | --- |
| Core | Windows, macOS and Ubuntu, Python 3.12, CLI, HTTP, stdio MCP, packaging, launch from ZIP | Optional native tests run separately. |
| Burden | Full design OLS, Fisher enumeration, BH, skipped sets, allele errors, audit drift | 400 simulated participants, unrelated model. |
| RVTESTS 2.1.0 | Nine combinations of outcome and test, exactCMC against carrier Fisher | CMC, Zeggini, SKAT and SKAT-O have execution and output checks, no independent statistical calibration. |
| REGENIE 4.1.3 | Both steps, 240 participants, 1,000 markers and a set mask | Quantitative synthetic example. Large binary cohorts are unbenchmarked. |
| SAIGE-GENE+ | Official Docker image and simulated upstream cohort, sparse null model, variance ratios and VCF group tests | One autosome, binary outcome. Sparse GRM supplied separately. |
| VEP / LOFTEE | Real offline VEP against Ensembl's small test cache. Fixture tests for LOFTEE flags, HC exclusions and mask propagation. | The complete GRCh38 plugin database has not been validated here. |
| LDSC | 10,000 artificial markers, observed h² ≈ 0.2739 and rg ≈ 0.5113 | The small fixture triggers an upstream warning. These values have no biological interpretation. |
| scDRS 1.0.2 | 320 cells, 2,000 features, 100 controls, two groups | Checks scoring and group output, not population-level inference. |
| gsMap | Install, version, command and signed-Z formatting | Full tissue analysis and the combined Compose benchmark remain unverified. |

## Reproduce checks

~~~sh
python -m pip install ".[server,test,spatial,alignment,pgxindex]"
python -m pytest -q -rs tests
python release.py
~~~

Use a fresh virtual environment and an empty dist directory. See the two workflows above for exact commands and upstream pins. `HGA_RVTESTS_INTEGRATION=1` enables the real VCF comparison with pysam. `HGA_NATIVE_TESTS=1` enables external tests in the corresponding prepared environment. Run only the target test in each environment. Synthetic tests never use private study inputs.

## Public data benchmark

The GEUVADIS development fixture divides 445 donors into groups of 223 and 222. The same molecular phenotype is analyzed in both groups. This design checks effect direction and numerical consistency. It cannot independently validate a disease association. The PBMC3k fixture checks count integrity on one donor. [Detailed development measurements](BENCHMARK.md) are preserved separately from release checks.

## Additional checks on the 1.0.0 main branch

| Workflow | Evidence on synthetic data | Remaining checks |
| --- | --- | --- |
| Meta-analysis | Reversed effects, varying per-variant study counts and two independent scalar references for DL and PM. Native PLINK 1.9 quantitative and log-odds examples. Linux CI runs METAL with both weighting schemes, GWAMA and METASOFT 2.0.1 on synthetic inputs. | Review the [GWAMA probability comparison](GWAMA.md). Overlap estimation and calibration of RE2 require separate checks. |
| GCTA 1.95.4 | Native COJO selection, joint and conditional analyses on 1,000 markers. Native fastGWA-MLM and GLMM on 240 participants with 3,500 markers. | Sparse GRM and phenotype quality remain study-specific. |
| GCTB 2.5.5 | Short native smoke runs covered the six individual models and SBayesC/S/R, plus SBayesRC with imputation. | BayesNS produced nonfinite effects on two small examples and HGA rejected them. A different initialization gave finite effects. See [model notes](BAYES.md). Short runs cannot establish convergence. |
| PRS | Native PRS-CS and PLINK 2 projection. SBayesR and SBayesRC score sums matched direct dosage products in 60 synthetic targets. | No external validation of discrimination, calibration or transferability. |
| TWAS | Model formats, signed statistics, command construction and output fixtures for FUSION, S-PrediXcan and S-MultiXcan. | End-to-end runs on a matched expression reference panel remain outstanding. |
| MAGMA and scDRS | Native MAGMA 1.10 with 200 gene tests, two sets and a conditioned gene property. The gene-to-cell bridge has fixture tests. | Real single-cell analysis with matched GWAS and gene IDs remains study-specific. |
| Native workflows | Subprocess, argument order, output existence, input fingerprints and drift tests. | The option space of all external programs has not been individually benchmarked. |

The native smoke checks used Linux binaries in an isolated guest where required. The test transport adapted paths between the Windows host and the guest. They do not establish native Windows support. For an installed Linux environment, run the relevant tests separately with `HGA_TEST_GCTA=1`, `HGA_TEST_PLINK=1` or `HGA_TEST_PLINK2=1`. Use `pytest -rs` to review skipped dependencies.
