# Public development benchmark

[中文](BENCHMARK.zh-CN.md) · [Release validation](VALIDATION.md)

These measurements describe development fixtures. They were not rerun as part of the release job. The [original record](https://github.com/vince595/human-genetic-agent/blob/4e641ae3b068485179d880e7a935cf579cf2af67/docs/benchmark-v022.md) provides tool provenance.

## Study design

- The Broad tensorQTL GEUVADIS fixture uses GRCh38, chromosome 18 and ENSG00000168461.12 within 50 kb of the transcription start site. Source URLs and hashes are in the package catalog.
- A deterministic split assigns 223 and 222 of the 445 donors to the two analyses. Each group uses 26 covariates. LD is computed from the pooled samples. A shared molecular phenotype drives the association in both groups.
- PLINK 2 provides a separate OLS reference for 368 tests. Excluding 50 palindromic SNPs leaves 318 pairs. Deliberate allele reversal must recover the same direction. Donor mismatches must fail.
- COJO and short-chain SBayesR tests check execution and outputs. Convergence and out-of-sample prediction were not evaluated. The SMR ratio and delta-method uncertainty and five coloc posteriors were checked separately. HEIDI was checked for execution only.
- PBMC3k is a single-donor Scanpy example with 2,700 cells, 32,738 features and 6,390,631 raw counts. It tests integrity and QC, not donor-level effects.

## Independent arithmetic check

The [released eQTLGen and coronary disease result table](https://download.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/SMR_results/cad_2018.smr) was used to recompute ratios, delta-method standard errors and chi-square P values for 15,525 probes. Maximum relative beta drift was 8.21 × 10⁻⁶, relative SE drift 8.11 × 10⁻⁶ and absolute log10 P drift 2.02 × 10⁻⁵. HEIDI was present for 15,420 probes. This arithmetic check did not rerun the original SMR models or recreate the LD reference.

## Measurements

| Tool or component | Tested version | Observed result |
|---|---|---|
| PLINK 1.9 | 1.9.2 | 445 samples x 368 SNP |
| PLINK 2 | 2.0.0-b.1.6 | 368 matched estimates |
| HGA cis-QTL | Development fixture | 223 discovery donors, 368 nominal pairs |
| tensorQTL | 1.0.10 | 368/368 concordant |
| HGA format converter | Development fixture | 318 aligned, 50 excluded |
| GCTA GRM | 1.95.4 | 240 samples x 1000 SNP |
| GCTA GREML | 1.95.4 | h2=0.557079, SE=0.178014 |
| GCTA COJO | 1.95.4 | 1 result row |
| GCTB SBayesR | 2.5.5 | 368 nonzero posterior effects; no convergence validation |
| SMR + HEIDI | 1.4.3 | P_SMR=3.527334e-34; 1 HEIDI |
| coloc | 5.2.3 | H4=0.998999994146; same phenotype in split cohorts |
| Scanpy / AnnData | 1.13.1 / 0.14.0 | 2700 x 32738; total=6390631 |

## Numerical checks

| Check | Observed | Criterion |
|---|---:|---|
| geuvadis_integrity | True | eq True |
| aligned_PLINK2_pairs | 368 | eq 368 |
| maximum_abs_beta | 4.9864674e-07 | le 1e-06 |
| maximum_abs_se | 4.9823023e-07 | le 1e-06 |
| maximum_abs_log10_p | 1.7907987e-06 | le 1e-05 |
| palindromic_exclusions | 50 | eq 50 |
| SMR_coloc_pairs | 318 | eq 318 |
| allele_swaps_detected | 318 | eq 318 |
| oriented_beta_max_drift | 6.9388939e-16 | le 1e-10 |
| donor_mismatch_rejected | True | eq True |
| tensorQTL_concordant | 368 | eq 368 |
| COJO_nonempty | True | eq True |
| SMR_HEIDI_available | 1 | eq 1 |
| coloc_posterior_available | 1 | eq 1 |
| coloc_independent_max_posterior_drift | 3.3306691e-16 | le 1e-10 |
| SMR_independent_relative_p_drift | 1.9765874e-05 | le 0.0003 |
| SBayesR_rows | 368 | eq 368 |
| SBayesR_nonzero | True | eq True |
| pbmc_integrity | True | eq True |
| PBMC_cells | 2700 | eq 2700 |
| PBMC_features | 32738 | eq 32738 |
| PBMC_counts | 6390631 | eq 6390631 |
