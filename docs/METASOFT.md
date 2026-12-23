# METASOFT and heterogeneity

Use `metasoft` for a GWAS meta-analysis of independent cohorts with comparable effect sizes. The action runs fixed effects (FE), conventional random effects (RE) and the Han–Eskin RE2 association test together. Prespecify the primary test. RE2 allows heterogeneity under the alternative hypothesis and reports a P value without a corresponding pooled effect or standard error.

Install Java and obtain [METASOFT 2.0.1](https://hanlab-snu.github.io/METASOFT/) from the authors. Set `HGA_METASOFT_JAR` to the absolute path of `Metasoft.jar`. Put Java on PATH or set `HGA_JAVA`. Copy the companion `HanEskinPvalueTable.txt` to the registered workspace. The [GWAS meta-analysis guide](META.md) describes the cohort input and harmonization rules.

Save the study as `workspace/studies/heterogeneity.json`.

```json
{
  "tasks": ["metasoft"],
  "build": "GRCh38",
  "outcome_type": "cc",
  "meta_studies": ["gwas/a.tsv", "gwas/b.tsv", "gwas/c.tsv"],
  "meta_overlap": "independent",
  "meta_scheme": "stderr",
  "metasoft_table": "references/HanEskinPvalueTable.txt"
}
```

Run `hga plan heterogeneity` and inspect the dependencies before `hga run heterogeneity`. Supply log odds ratios for case-control traits. Each SNP must appear in at least two cohorts. HGA preserves registered cohort order, encodes absent study pairs as `NA NA`, and checks native FE estimates, standard errors, study counts and Cochran Q against independently pooled values.

Read `metasoft.tsv` for the oriented alleles, FE and RE results, `PVALUE_RE2`, Q, its P value, I² (%) and estimated between-study variance. The unmodified `metasoft.out` contains study-level probabilities. Review `metasoft.log` and investigate heterogeneity before interpreting the association. HGA does not request binary effects or m-values. The native test runs the authors’ Java 2.0.1 release on a synthetic variant with one missing cohort. For a local repeat, export `HGA_TEST_METASOFT=1` and set `HGA_TEST_RE2_TABLE` to the original probability table alongside the Java settings. Run `python -m pytest tests/test_metasoft.py`. The fixture checks the conventional estimates and protects against changes in the RE2 output. It does not independently calibrate RE2.
