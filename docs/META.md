# GWAS meta-analysis

Use a separate summary file for each cohort. Choose an estimand before pooling.

| Action | Model | Output for variants in at least two cohorts |
| --- | --- | --- |
| `meta_ivw` | Inverse-variance fixed effect, implemented in HGA | `meta_ivw_fixed.tsv` |
| `meta_random` | Random effects with DL or Paule–Mandel τ², including a fixed-effect comparison | `meta_random.tsv` |
| `gwama` | GWAMA fixed and random effects | [Both tables](GWAMA.md) |
| `metasoft` | METASOFT fixed, random and Han–Eskin RE2 | [Test definitions](METASOFT.md) |
| `metal`, `meta_scheme="stderr"` | METAL inverse-variance weighting and heterogeneity | `metal_fixed.tsv` and native `metal1.tbl` |
| `metal`, `meta_scheme="samplesize"` | METAL signed Z with sample-size weights and optional overlap correction | `metal_shared.tsv` and native `metal1.tbl` |
| `plink_meta` | PLINK 1.9 fixed and DerSimonian–Laird random effects | `plink_meta.meta` and `plink_meta_fixed.tsv` |

## Register a study

Save the following as `workspace/studies/height.json`. Place the two input files under `workspace/gwas/`. HGA fingerprints each input separately.

~~~json
{
  "tasks": ["meta_ivw"],
  "build": "GRCh38",
  "outcome_type": "quant",
  "meta_overlap": "independent",
  "meta_scheme": "stderr",
  "meta_studies": ["gwas/cohort_a.tsv.gz", "gwas/cohort_b.tsv.gz"]
}
~~~

~~~sh
hga --root workspace plan height
hga --root workspace run height
~~~

For an external analysis change `tasks` to `["metal"]` or `["plink_meta"]`. Set `HGA_METAL` to a recent [METAL executable](https://github.com/statgen/METAL) with position tracking and output precision controls. Set `HGA_PLINK` to [PLINK 1.9](https://www.cog-genomics.org/plink/1.9/postproc#meta_analysis) for `plink_meta`. Both tools can also be discovered on `PATH`. HGA generates a METAL control file and normalized cohort tables under the run directory. Treat the directory as study data. The adapters hold summary tables and a running union of markers in memory. Splitting large independent analyses by chromosome can reduce peak memory use.

## Harmonize cohorts

- Use CSV or TSV, optionally gzip compressed, with the usual HGA GWAS columns `SNP CHR POS EA NEA EAF BETA SE P N`. Use autosomal biallelic SNVs, unique identifiers, positive SE, finite effects, two-sided `0 < P ≤ 1`, `0 < EAF < 1` and per-variant `N > 2`. Supply the same build, forward strand and phenotype definition in all cohorts.
- For `quant`, use compatible trait units and transformations for inverse-variance weighting. For `cc`, use log odds ratios with their log-scale SE and consistent case coding. In sample-size weighting, provide signed effects and appropriate per-variant weights in `N`. For unbalanced case-control cohorts consider effective N, calculated as 4 / (1 / cases + 1 / controls).
- Confirm cohort independence before specifying `independent`. Shared controls also create dependence. For possible overlap only `metal` with `meta_scheme="samplesize"` accepts `meta_overlap="estimate"`. This requests METAL's [overlap correction](https://github.com/statgen/METAL#new-features) and omits the independent-study heterogeneity calculation. Use genome-wide data and inspect the number of informative markers by weight bin in `metal.log`. The estimate can be unstable with sparse markers. The adapter does not accept a known covariance matrix.
- HGA removes A/T and C/G pairs before pooling. Every retained pair contains one A or T, which HGA uses as the effect allele. It reverses BETA and complements EAF for swaps. Conflicting coordinates or incompatible retained alleles at a shared ID stop the analysis. HGA does not infer ancestry, phenotype compatibility, genomic strand or participant overlap from summary headers.

## Read the result

The `*_fixed.tsv` files contain HGA's full-precision fixed-effect estimates. For the external inverse-variance methods HGA also checks native fixed effects, variant coverage and alleles against its calculations before writing these files. The [fixed-effect estimator](https://pmc.ncbi.nlm.nih.gov/articles/PMC4127980/) weights each BETA by 1 / SE². The pooled SE is the inverse square root of the total weight. `K` counts contributing studies, `N` sums their supplied sample sizes, and `EAF` is weighted by those sample sizes. Inspect `EAF_MIN` and `EAF_MAX` for frequency discrepancies. Review Cochran's `Q`, its upper-tail `P_HET` with K − 1 degrees of freedom, and `I2_PCT`, which is truncated at zero. Heterogeneity measures have limited precision with few studies.

PLINK's native `N` counts studies and its `Q` column holds a P value. For `cc`, native PLINK effects are odds ratios and HGA's fixed effects remain log odds ratios. Review `P(R)` and `OR(R)` or `BETA(R)` for random effects. METAL's unfiltered output can contain single-cohort variants. The sample-size scheme reports signed Z statistics without estimating pooled BETA or SE.

To reuse a fixed-effect result, point a new registered study's `summary` to `runs/<run-id>/<action>_fixed.tsv`. Review population suitability before any LD-based analysis. If `p_underflow` is positive, inspect `NEG_LOG10_P`. HGA GWAS QC requires a representable positive P and will reject those zeros.

## Random effects and downstream reuse

Register `meta_random` with independent cohorts. Set `meta_tau` to `dl` for the DerSimonian–Laird moment estimator (default) or `pm` for the Paule–Mandel estimating equation. Both use the same per-marker harmonization and missing-study handling as `meta_ivw`. At least two cohorts must contribute. In `meta_random.tsv` the main `BETA SE P` columns describe the random-effects mean. `BETA_FIXED SE_FIXED P_FIXED` are supplied alongside them. `TAU2` is the estimated between-study variance on the effect scale and `CI_LOWER CI_UPPER` form the normal 95% confidence interval for the mean. `Q P_HET I2_PCT` use the conventional fixed-weight Cochran Q definition for comparability across estimators.

The weights are 1 / (SE² + τ²). DL truncates negative moment estimates at zero. PM solves the generalized Q equation by bisection and sets τ² to zero when Q at zero is at most K − 1. The intervals treat estimated τ² as known. With few cohorts the normal approximation can understate uncertainty. Check the [Cochrane statistical methods](https://www.cochrane.org/authors/handbooks-and-manuals/handbook/current/chapter-10) and [Paule–Mandel reference implementation](https://www.statsmodels.org/stable/generated/statsmodels.stats.meta_analysis.combine_effects.html). Prespecify a primary analysis. HGA never selects the most significant model per SNP.

~~~json
{
  "tasks": ["meta_ivw", "meta_random", "gwas"],
  "build": "GRCh38",
  "outcome_type": "cc",
  "meta_studies": ["gwas/a.tsv.gz", "gwas/b.tsv.gz", "gwas/c.tsv.gz"],
  "meta_overlap": "independent",
  "meta_tau": "pm",
  "summary_from": "meta_random"
}
~~~

`summary_from` binds the selected result to `gwas` and any tasks requiring it. Register the producer and omit the separate `summary` path. Use `meta_ivw`, `metal` (standard errors), `plink_meta` or `gwama` for fixed effects. Use `meta_random` for the random mean. With `--tasks gwas` the planner runs only the chosen producer and QC. A full run creates both requested analyses. Use a separate study and a validated output file when comparing a different model or changing downstream assumptions. A sample-size weighted Z alone cannot supply pooled effects. Check whether the pooled ancestry composition, heterogeneity, effective sample sizes and LD assumptions are appropriate for each subsequent method.

[GWAMA](GWAMA.md) returns a fixed and a random analysis. [METASOFT](METASOFT.md) adds Han–Eskin RE2. [MR-MEGA](https://genomics.ut.ee/en/tools) is accessible through `hga native mrmega -- …` for meta-regression on ancestry axes. These approaches answer different questions. A random-effects model alone does not address participant overlap, including shared controls. Random estimation retains per-cohort effects and standard errors in memory and evaluates variants in batches.

## Verify a METAL installation

Set `HGA_METAL` to an absolute executable path. Run `HGA_TEST_METAL=1 python -m pytest -q tests/test_meta.py -k real_metal` in a POSIX shell. This checks both independent-cohort schemes against two synthetic files with reversed effect alleles. Overlap estimation needs a separate genome-wide check. Use `hga --root workspace plan height` to inspect cohort count, effect scale, weighting and overlap settings before launching a real study.
