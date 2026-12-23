# GCTB models for genetic architecture and prediction

Decide what data can enter the model before choosing a prior. HGA exposes two registered model families plus an SBayesR shortcut. Use the [GCTB manual](https://gctbhub.cloud.edu.au/software/gctb/) for model-specific assumptions, input formats and the parameterization in your installed version. Set `HGA_GCTB` to the executable path if necessary.

| Scientific goal | Individual-level model for `bayes` | Summary model for `sbayes` |
| --- | --- | --- |
| Estimate a sparse set of effects using a point mass and a heavy-tailed prior | `BayesB` | — |
| Fit a point mass and a normal component | `BayesC` | `SBayesC` |
| Model the dependence of effect variance on allele frequency | `BayesS` | `SBayesS` |
| Fit the nested window variants of BayesC or BayesS | `BayesN`, `BayesNS` | — |
| Estimate effects across multiple variance components | `BayesR` | `SBayesR` |

## Individual-level quantitative outcome

```json
{
  "tasks": ["bayes"],
  "gctb_model": "BayesS",
  "build": "GRCh38",
  "bfile": "training/cohort",
  "pheno": "training/height.txt",
  "outcome_type": "quant",
  "qcovar": "training/covariates.txt",
  "chain_length": 25000,
  "burn_in": 5000,
  "seed": 17
}
```

The PLINK prefix is the training cohort. Provide a headerless phenotype table with FID, IID and one quantitative trait. The optional headerless `qcovar` table contains FID and IID followed by numeric fixed effects and maps to GCTB `--covar`. Use complete data for all training subjects, with one row per FID/IID. Perform population, batch, relatedness and variant QC before training. For BayesN and BayesNS, HGA explicitly passes `--wind` with the value of `gctb_window_mb`, defaulting to 1 Mb. GCTB 2.5.5 can exit with a success code and no fitted model when this flag is omitted.

## Summary statistics with external LD

```json
{
  "tasks": ["sbayes"],
  "gctb_model": "SBayesS",
  "build": "GRCh37",
  "summary": "discovery/trait.tsv",
  "ancestry": "EUR",
  "ld_build": "GRCh37",
  "ld_ancestry": "EUR",
  "ldm": "references/discovery.ldm.sparse",
  "chain_length": 25000,
  "burn_in": 5000,
  "seed": 17
}
```

HGA first runs `gwas` to produce `gwas.ma`. Supply a single GCTB LD prefix ending in `.full`, `.band`, `.shrunk` or `.sparse` with matching `.info` and `.bin` files. Verify that sample ancestry, genome build, marker coverage, coding and allele frequencies are compatible with discovery. HGA compares the build and ancestry declarations. These checks cannot establish LD suitability from the binary matrix. For an SBayesR fit on a small region with on-demand LD, select the separate `sbayesr` shortcut.

## Priors, diagnostics and reuse

For `bayes` and `sbayes`, optional `gctb_hsq` sets an initial heritability. Use `gctb_pi` as a one-element list for a single nonzero mixture component. In BayesR and SBayesR, either keep the upstream defaults or supply both `gctb_pi` and `gctb_gamma` with matching lengths. The probabilities must sum to one and the first scale must equal zero. These settings do not apply to the separate `sbayesr` shortcut or the combined fitting and scoring actions.

Save one configuration as `workspace/studies/model.json`, then run `hga plan model` followed by `hga run model`. HGA checks the parameter output and parses effect and inclusion estimates from `bayes.snpRes` or `sbayes.snpRes`. Compare traces and posterior summaries in independent runs with different seeds. A finite effect estimate or high posterior inclusion probability alone cannot establish convergence or causality.

To score an independent cohort, select the fitted `.snpRes` as `prs_weights` in a separate `prs_score` study. For SBayesR or annotation-informed SBayesRC with direct target projection, see [polygenic scoring](PRS.md).

## Native checks and a BayesNS limitation

In short synthetic smoke tests, GCTB 2.5.5 produced finite effect tables for all nine model families in at least one configuration. We used 240 simulated individuals and 100 variants to check argument handling and file formats. The short chains do not measure convergence or predictive performance.

BayesNS produced nonfinite posterior values under the initial settings in both the 240 × 100 fixture and a 500 × 500 fixture. HGA rejected those runs despite the zero process exit codes. In a separate diagnostic on the smaller fixture, a 0.2 Mb window, initial pi of 0.5, seed 77 and 150 iterations with 50 discarded gave a finite table. This fixture-specific result does not justify a change in priors for real data. HGA leaves priors unchanged unless explicitly configured. Investigate numerical warnings, model assumptions and independent chains before interpreting results.
