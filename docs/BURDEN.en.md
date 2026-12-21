# Rare variant association

[中文](BURDEN.md) · [Home](../README.md) · [Annotation and cohort pipelines](PIPELINES.md)

Start with independent samples, a prespecified phenotype and a defensible set of qualifying variants. Keep sample IDs and uncensored counts local. GWAS summary statistics alone cannot drive these two actions. For related samples, review the [SAIGE-GENE+ setup](PIPELINES.md).

## Check the built-in example

~~~sh
python start.py demo --burden
python start.py ask demo-burden-cc "case-control carrier burden"
python start.py run demo-burden-cc
python start.py verify RUN_ID
~~~

The first command creates two studies and analyzes the quantitative trait. Run it only once per workspace. Reuse `run demo-burden` for subsequent quantitative runs. Among 400 simulated participants, 15 of 92 cases and 6 of 308 controls carry a qualifying allele in set A. The two-sided Fisher P is approximately 1.61655 × 10⁻⁶. The example includes a planted effect and cannot estimate real-world power.

## Explicit variant membership

Save the JSON under `results/studies/rare.json` for the source launcher. Inspect the example tables under `results/demo-burden-data/`.

~~~json
{
  "tasks": ["burden"], "build": "GRCh38", "dosage": "data/dosage.tsv",
  "variant_sets": "data/sets.tsv", "burden_pheno": "data/trait.tsv",
  "covariates": "data/cov.tsv", "burden_model": "linear",
  "burden_max_eaf": 0.01, "burden_min_variants": 1
}
~~~

| File | Fields in order |
| --- | --- |
| dosage | SNP CHR POS EA NEA, then one column per sample. One biallelic autosomal locus per position. Use explicit DNA alleles and EA dosage in [0,2]. Normalize indels upstream. |
| variant_sets | SET SNP EA NEA. Overlap between sets is allowed. Duplicate membership within a set and allele mismatches are rejected. |
| burden_pheno | IID Y. One complete row per participant. Order can differ from genotype order. |
| covariates | IID and numeric covariates. Do not include an intercept. |

Use CSV or TSV with headers, optionally gzip compressed. Remove missing values and sentinel codes upstream. With registered `plink` and `bfile` you can omit dosage for SNVs. Match PLINK COUNTED to EA. For automatic membership generation follow the [CSQ guide](PIPELINES.md).

- `linear` sums EA dosage within each set. Ordinary least squares includes an intercept and optional covariates. BETA is the change per additional dosage unit. SE uses the conventional linear model variance estimate. P is two-sided.
- `fisher` takes hard calls 0/1/2 and Y coded 0 for controls, 1 for cases. Omit covariates. Any positive sum defines a carrier. Inspect the 2 × 2 counts and odds ratio. A zero cell can yield infinite odds.
- The default threshold retains 0 < EA dosage sum / (2N) ≤ 0.01. The algorithm never flips a common EA to the other allele. Inspect `burden_variants.tsv` for membership and exclusions, and `burden.tsv` for P, Q_BH and skip reasons.

## Indexed VCF with RVTESTS

Install [RVTESTS 2.1.0](https://github.com/zhanxw/rvtests/releases/tag/v2.1.0) using `python start.py fetch-tools --rvtests` on Linux x86-64 or Windows x64. The installer checks the archive SHA-256. The Windows binary is 32-bit. For large runs prefer Linux. Alternatively set `HGA_RVTEST` to the absolute path of a compatible executable. HGA passes `--noweb` to disable upstream update checks.

~~~json
{
  "tasks": ["rvtests"], "build": "GRCh38",
  "rvtests_vcf": "data/cohort.vcf.gz", "rvtests_sets": "data/regions.set",
  "burden_pheno": "data/trait.tsv", "outcome_type": "cc",
  "rvtests_test": "skato", "rvtests_max_maf": 0.01
}
~~~

Use prefiltered, coordinate-sorted, BGZF-compressed VCF with complete diploid biallelic GT and adjacent .tbi. Rebuild the index after changes. The headerless set file contains a unique name and 1-based, closed, sorted disjoint intervals on chromosomes 1–22. Only prefiltering the VCF or defining precise intervals enforces functional membership.

~~~text
GENE_A 1:100-102,1:250-300
GENE_B 2:500-600
~~~

| rvtests_test | Outcomes | Covariates | Reported statistic |
| --- | --- | --- | --- |
| cmc, zeggini | quant, cc | Optional | Upstream Pvalue |
| exactCMC | cc | No | PvalueTwoSide |
| skat | quant, cc | Optional | Q and Pvalue |
| skato | quant, cc | Optional | Q, rho and Pvalue |

Use one model per registered study. For cc keep the input coded 0/1. HGA generates temporary PED coding 1/2 and cleans up temporary phenotype and covariate tables. The upstream MAF ceiling applies to interval tests. Sample loss in returned rows fails validation. Check `rvtests.tsv`, `rv.*.assoc`, `rv.log` and `rvtests_process.log`. The wrapper uses SKAT Pvalue, not the separate permutation column. A missing set is labeled not_returned and must not be interpreted as negative.

## Interpretation

Both routes apply BH within each action to estimable sets only. Define a joint testing family separately when comparing traits, thresholds or masks. Effects in opposing directions can reduce burden test power. Inspect ancestry, batch, callability and sparse outcomes. Agreement between two carrier tests does not validate a kernel method. See the [RVTESTS manual](https://zhanxw.github.io/rvtests/) for method definitions and implementation differences.
