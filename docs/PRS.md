# Polygenic scoring

Use a fixed set of signed per-allele effects to score a target cohort, or estimate effects from GWAS summary statistics first. HGA runs PLINK 2 for the final projection in all four workflows.

| Action | Weight source | Additional registered input |
| --- | --- | --- |
| `prs_score` | Existing weights | `prs_weights` as TSV/CSV or a GCTB `.snpRes` file |
| `prs_sbayesr` | GCTB SBayesR | `summary`, `ld_build`, `ld_ancestry`, `ldm` as a GCTB binary LD prefix |
| `prs_sbayesrc` | GCTB SBayesRC after GWAS imputation | `summary`, `ld_build`, `ld_ancestry`, `prs_eigen`, `prs_annot` |
| `prs_cs` | PRS-CS or PRS-CS-auto | `summary`, `ld_build`, `ld_ancestry`, `prs_ldpanel`, `prs_n_gwas` |

## Apply existing weights

Save this example as `workspace/studies/score.json`. Paths are relative to the workspace. Set `HGA_PLINK2` to a trusted PLINK 2 executable if it is outside the managed directory and PATH.

```json
{
  "tasks": ["prs_score"],
  "build": "GRCh38",
  "ancestry": "EAS",
  "prs_target": "cohorts/held_out",
  "prs_target_build": "GRCh38",
  "prs_target_ancestry": "EAS",
  "prs_weights": "models/trait.tsv",
  "prs_min_match": 0.9
}
```

```bash
hga plan score
hga run score
```

The weight table requires `SNP CHR POS EA NEA BETA`. Supply signed effects for EA, including log odds for a logistic model. For an existing GCTB `.snpRes`, HGA selects `Name Chrom Position A1 A2 A1Effect` by header. The target prefix identifies a BED/BIM/FAM trio with numeric autosomal chromosomes, unique SNP IDs and unique FID/IID pairs. Confirm that the source and target use the same genome build and strand convention. HGA requires matching declared builds, checks positions and both alleles, allows reversed allele order and excludes A/T and C/G SNPs. It stops on allele conflicts or a match fraction below `prs_min_match` (default 0.90 among non-ambiguous input weights). Removing variants changes a published model. Check the retained weights before interpreting any score.

## Estimate weights and score in one run

All three fitting routes first run `gwas` on the registered summary table. Match `ld_build` and `ld_ancestry` to the discovery GWAS. Record the target ancestry separately. Keep discovery, tuning and evaluation samples independent. LD choice, sex and ancestry composition, and phenotype definitions affect score transfer.

### GCTB

```json
{
  "tasks": ["prs_sbayesr"],
  "build": "GRCh37",
  "ancestry": "EUR",
  "summary": "discovery/trait.tsv",
  "ld_build": "GRCh37",
  "ld_ancestry": "EUR",
  "ldm": "references/eur.ldm.sparse",
  "prs_target": "cohorts/validation",
  "prs_target_build": "GRCh37",
  "prs_target_ancestry": "EUR",
  "seed": 17
}
```

Set `HGA_GCTB` or install GCTB on PATH. Use `sbayesr` alone for estimation without target scoring. The small-region fallback builds full LD from `bfile` for at most 5,000 markers on one chromosome. For a large study, prepare a matching LD matrix.

For `prs_sbayesrc`, replace `ldm` with `"prs_eigen": "references/ldm/ldm.info"` and `"prs_annot": "references/annot.txt"`. The directory must include `snp.info` and every `block<ID>.eigen.bin` listed in the seven-column block index. The annotation matrix starts with SNP and intercept followed by functional annotations. HGA runs `--impute-summary`, fits `--sbayes RC` on `rc.imputed.ma` and reads `sbayesrc.snpRes`. Inspect missingness, imputation, allele-frequency discrepancies, MCMC diagnostics and agreement between independent seeds. The [GCTB tutorial](https://gctbhub.cloud.edu.au/software/gctb/) recommends rebuilding the eigen reference when over 30% of its variants are absent from the GWAS.

To fit the annotation-informed model without a target cohort or PLINK 2, register just `sbayesrc`. The following configuration ends after estimating posterior effects. To project them later, use the resulting `sbayesrc.snpRes` as `prs_weights` with `prs_score`.

```json
{
  "tasks": ["sbayesrc"],
  "build": "GRCh37",
  "ancestry": "EUR",
  "summary": "discovery/trait.tsv",
  "ld_build": "GRCh37",
  "ld_ancestry": "EUR",
  "prs_eigen": "references/ldm/ldm.info",
  "prs_annot": "references/annot.txt"
}
```

### PRS-CS

```json
{
  "tasks": ["prs_cs"],
  "build": "GRCh37",
  "ancestry": "EAS",
  "summary": "discovery/trait.tsv",
  "ld_build": "GRCh37",
  "ld_ancestry": "EAS",
  "prs_ldpanel": "references/ldblk_1kg_eas/snpinfo_1kg_hm3",
  "prs_n_gwas": 150000,
  "prs_target": "cohorts/validation",
  "prs_target_build": "GRCh37",
  "prs_target_ancestry": "EAS",
  "seed": 17
}
```

Install [PRS-CS](https://github.com/getian107/PRScs) with its Python dependencies and script siblings. Set `HGA_PRSCS` to the trusted `PRScs.py` and optionally `HGA_PRSCS_PYTHON` to its interpreter. Use the official panel directory name, for example `ldblk_1kg_eas` or `ldblk_ukbb_eur`. HGA fingerprints the SNP index and each requested chromosome HDF5. Confirm rsID compatibility. Provide the study-level GWAS sample size according to your discovery design. It is a distinct input from per-variant N. Omit `prs_phi` for automatic shrinkage or specify a positive fixed value selected independently. By default HGA requests all autosomes. For a chromosome-specific analysis supply, for example, `"prs_chromosomes": [22]`. The PRS-CS route excludes strand-ambiguous SNPs before fitting. Its match fraction uses the emitted posterior weights, which PRS-CS has already intersected with the reference and target. Inspect the fit log for earlier attrition.

## Outputs and interpretation

For each action, inspect `<action>.weights.tsv`, `<action>.sscore.vars`, `<action>.sscore` and the fit and projection logs. HGA verifies the SNP list, participant IDs, finite sums and allele counts. The [PLINK 2 scoring step](https://www.cog-genomics.org/plink/2.0/score) yields an uncentered weighted dosage sum in `BETA_SUM`. It uses the default frequency-based imputation for missing calls. Use an adequately sized, QCed cohort for frequency estimation and inspect `ALLELE_CT` for missing data. Protect individual-level outputs. Assess predictive performance, calibration and subgroup validity in held-out data before drawing conclusions. The raw score has no absolute-risk interpretation.

## Synthetic implementation checks

The opt-in `HGA_TEST_PLINK2=1` test in [test_prs.py](../tests/test_prs.py) checks the weighted sums for 60 simulated samples with reversed allele order and a palindromic marker. It passed using PLINK 2 v2.0.0-b.1.6LM. In separate Linux guest checks, GCTB 2.5.5 fitted SBayesR and SBayesRC weights on synthetic data for 1,000 individuals and 100 markers. Each model's PLINK 2 scores for 60 held-out subjects agreed with direct dosage-weight products to within `1e-5`. The [PRS-CS revision tested](https://github.com/getian107/PRScs/tree/fbc9ec017652f0b40a6ab47f63747d97fa7d033b) also completed the fit and projection on a synthetic two-marker LD panel. These tests cover file formats and scoring arithmetic. They do not assess model calibration or predictive accuracy.
