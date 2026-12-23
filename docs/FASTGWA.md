# GCTA fastGWA cohort association

Choose `fastgwa` for a single phenotype measured in a genotyped cohort with a sparse genetic relationship matrix (GRM). HGA requests [fastGWA-MLM](https://yanglab.westlake.edu.cn/software/gcta/#fastGWA) for `outcome_type="quant"` and [fastGWA-GLMM](https://yanglab.westlake.edu.cn/software/gcta/#fastGWA-GLMM) for `"cc"`. These invoke `--fastGWA-mlm` and `--fastGWA-mlm-binary` respectively.

## Registration

Save as `workspace/studies/cohort.json`. Set `HGA_GCTA64` to the executable path if GCTA is outside the normal tool search path.

~~~json
{
  "tasks": ["fastgwa"],
  "build": "GRCh38",
  "bfile": "cohort/genotypes",
  "pheno": "cohort/trait.txt",
  "qcovar": "cohort/pcs.txt",
  "outcome_type": "quant",
  "fastgwa_grm": "cohort/kinship",
  "threads": 4
}
~~~

~~~sh
hga --root workspace plan cohort
hga --root workspace run cohort
~~~

- Supply a QCed PLINK BED/BIM/FAM prefix with genome-wide coverage. GCTA 1.95.4 requires at least 2,000 usable autosomal SNPs for model tuning. A small locus alone may fail.
- Use headerless `FID IID Y` and optional headerless `FID IID covariate1 covariate2 ...` with complete numeric values. Code controls as 0 and cases as 1 for GLMM. Omit `qcovar` if unused. All sample sets must match exactly by FID and IID.
- Supply an existing GCTA sparse GRM prefix. The `.grm.id` file lists FID and IID. Each `.grm.sp` line holds two zero-based indices into that file and one relationship coefficient. Provide each unordered pair once, with a positive diagonal for every participant. These checks validate structure and identifiers. Verify the matrix's underlying cohort, relatedness model and suitability for the phenotype independently.

## Review the fitted model

Open `fastgwa.log` to confirm model fitting, variant filtering and convergence. GCTA can use linear regression for a quantitative outcome with little evidence for genetic variance. HGA reports the requested model and whether the log mentions linear regression.

The raw `association.fastGWA` file retains the native output. `fastgwa.tsv` uses `EA`, `NEA` and `EAF` for A1, A2 and AF1. For GLMM, HGA keeps converged variants in this table and counts nonconverged rows separately. Use `P` for the final association test and retain `P_noSPA` as a diagnostic. Check underflow and marker compatibility before reusing this table as an HGA GWAS input. Standard GWAS QC accepts autosomal SNVs with strictly positive P.

The test fixture uses 240 synthetic individuals, simulated pairwise kinship and 3,500 markers. Set `HGA_TEST_GCTA=1` to enable both native tests in `tests/test_fastgwa.py`.
