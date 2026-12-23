# GWAMA fixed and random effects

Use `gwama` to fit a fixed-effect model and a DerSimonian–Laird random-effects model on the same set of independent cohorts. This action uses [GWAMA 2.2.2](https://genomics.ut.ee/en/tools). Set `HGA_GWAMA` to the installed executable or put `GWAMA` on the search path.

## Register a study

Save this example as `workspace/studies/gwama_demo.json`. The [GWAS meta-analysis guide](META.md) describes the input fields, effect alignment, sample sizes and phenotype requirements. Use the same genome build and trait definition throughout. Shared controls violate the independence assumption.

~~~json
{
  "tasks": ["gwama", "gwas"],
  "build": "GRCh38",
  "outcome_type": "cc",
  "meta_overlap": "independent",
  "meta_scheme": "stderr",
  "meta_tau": "dl",
  "meta_studies": ["data/cohort1.tsv.gz", "data/cohort2.tsv.gz"],
  "summary_from": "gwama"
}
~~~

~~~sh
hga --root workspace plan gwama_demo
hga --root workspace run gwama_demo
~~~

For meta-analysis alone, use `"tasks": ["gwama"]` and omit `summary_from`. With both actions registered, `summary_from` sends the fixed-effect file to GWAS QC. Register `gwama_random.tsv` separately as a new study's `summary` if the random-effects model is your prespecified primary analysis.

## Effect scales and checks

GWAMA accepts signed effects and standard errors with `-qt`. HGA uses that interface for both outcomes. For `quant` supply linear regression coefficients on a common scale. For `cc` supply log odds ratios and their log-scale standard errors. The estimates in both output tables remain on the input scale. Exponentiate a pooled log odds ratio once for presentation as an odds ratio. Do not put an odds ratio directly into `BETA`.

HGA removes palindromic markers and single-cohort variants, validates shared coordinates and alleles, and orients cohort effects before writing the GWAMA file list. It passes the five mandatory signed-effect fields to GWAMA. Study-level sample counts and frequencies are retained in HGA's harmonization records and pooled tables. GWAMA's native N and frequency columns can contain missing-value sentinels.

| File | Contents |
| --- | --- |
| `gwama.in` and `gwama_input_*.tsv` | Cohort order and harmonized inputs |
| `gwama_fixed.out` and `gwama_random.out` | Native results, including effect directions and heterogeneity statistics |
| `gwama_fixed.tsv` | Full-precision fixed effects, SE, P, K, N, EAF, Cochran Q, heterogeneity P and I² in percent |
| `gwama_random.tsv` | Full-precision random effects, confidence limits, between-study variance and fixed-effect comparison |

HGA independently calculates both estimates and checks native marker coverage, allele orientation, study counts, effect sizes, standard errors, association P values and fixed-effect Q before reporting the full-precision results. The two TSV files retain the program's printed probability in `P_GWAMA`. The main `P` uses the full-precision two-sided normal tail. For example, the Ubuntu package 2.2.2+dfsg-5 reported 0.025369 at Z = 2.236068 on a synthetic variant, compared with 0.0253473 from the normal tail. HGA checks the native Z directly, then checks whether the probability is consistent within 0.005 Z units and six-decimal rounding. The metrics give the maximum absolute probability difference for each model. Inspect heterogeneity and cohort-level effects before interpreting a pooled association. Random-effects inference can be unstable with few cohorts. See the [GWAMA methods paper](https://doi.org/10.1186/1471-2105-11-288) and [program options](https://manpages.debian.org/trixie/gwama/GWAMA.1.en.html).

The optional test `HGA_TEST_GWAMA=1 python -m pytest tests/test_gwama.py` requires a local GWAMA installation.
