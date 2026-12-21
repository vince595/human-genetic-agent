# External analysis pipelines

[中文](PIPELINES.zh-CN.md) · [Home](../README.md) · [Burden models](BURDEN.en.md)

Use a dedicated workspace. Put each JSON example in `studies/<id>.json`, then replace the example paths with your actual inputs. The examples use separate studies to make the sample selection and analysis family explicit. HGA never downloads cohort files, VEP caches or GRMs.

~~~sh
hga --root ./workspace refs --study ID
hga --root ./workspace plan ID
hga --root ./workspace run ID
hga --root ./workspace verify RUN_ID
~~~

The launcher equivalent is `python start.py plan ID` with studies under `results/studies/`. Use absolute paths for environment variables. Set them in the process launching the CLI or MCP server. Keep programs and plugin code under operator control. Native tools are separate installations.

## 1 · REGENIE

[Upstream options](https://rgcgithub.github.io/regenie/options/) · [Binaries](https://github.com/rgcgithub/regenie/releases/tag/v4.1.3)

Place the Linux x86-64 executable on PATH as `regenie` or set `HGA_REGENIE`. The example runs prediction on genome-wide QCed markers, then uses chromosome-excluded predictions to test a second PLINK dataset. Omit `test_bfile` to test the first dataset. Each prefix requires .bed/.bim/.fam.

~~~json
{
  "tasks": ["regenie"], "build": "GRCh38", "outcome_type": "quant",
  "bfile": "data/common", "test_bfile": "data/exome",
  "association_pheno": "data/traits.tsv", "phenotype_column": "Y",
  "association_covariates": "data/cov.tsv", "threads": 4, "regenie_block": 1000
}
~~~

Use whitespace-delimited tables headed `FID IID Y` and optionally `FID IID age PC1 PC2`. Use unique IID, complete numeric covariates and matching FID/IID in both cohorts. Remove missing values upstream, including the -9 sentinel. Use `cc` and 0/1 for binary outcomes. Binary step 2 enables approximate Firth correction.

For region masks supply all three upstream files as `regenie_sets`, `regenie_annotations` and `regenie_masks`. These are the native set list, annotation file and mask definition. The wrapper uses maximum genotype per mask and `set_max_maf` as the AAF bin (default 0.01). Review `fit_pred.list`, the .loco file, `assoc_Y.regenie`, test counts and missing statistics. LOG10P denotes −log₁₀(P).

## 2 · SAIGE-GENE+

[Null model](https://saigegit.github.io/SAIGE-doc/docs/set_step1.html) · [Group tests](https://saigegit.github.io/SAIGE-doc/docs/set_step2.html) · [Sparse GRM](https://saigegit.github.io/SAIGE-doc/docs/createSparseGRM.html)

Install SAIGE and Rscript together. Set `HGA_SAIGE_STEP1` and `HGA_SAIGE_STEP2` to the trusted step1_fitNULLGLMM.R and step2_SPAtests.R files from the same release. Set `HGA_RSCRIPT` when Rscript is outside PATH. Precompute a sparse GRM with ordered sample IDs. Select a step 1 marker panel covering the required MAC categories.

~~~json
{
  "tasks": ["saige_gene"], "build": "GRCh38", "outcome_type": "cc",
  "bfile": "data/variance_panel", "association_pheno": "data/traits.tsv",
  "association_covariates": "data/cov.tsv", "phenotype_column": "Y",
  "sparse_grm": "data/grm.mtx", "sparse_ids": "data/grm.mtx.sampleIDs.txt",
  "saige_chrom": 1, "saige_vcf": "data/chr1.vcf.gz",
  "saige_groups": "data/chr1.groups", "saige_annotations": "lof,missense:lof",
  "set_max_maf": 0.01, "threads": 4
}
~~~

Use the phenotype contract above. This workflow fits a sparse-GRM null model, estimates categorical variance ratios and runs a single autosome with LOCO disabled. Supply GT in a BGZF VCF with a .csi index, matching variant IDs and a native group file. Check phenotype exclusions and actual sample count in the logs. `phenotypes_supplied` counts submitted rows.

~~~text
GENE1 var 1:100:A:C 1:250:C:G
GENE1 anno lof missense
~~~

Read `saige.tsv` alongside the marker lists and null model diagnostics. Pvalue, Pvalue_Burden and Pvalue_SKAT are distinct outputs. The minimum over masks is descriptive. Plan multiplicity correction before interpretation.

## 3 · VEP → LOFTEE → Burden

[Ensembl VEP](https://www.ensembl.org/info/docs/tools/vep/script/vep_options.html) · [LOFTEE GRCh38](https://github.com/konradjk/loftee/tree/grch38)

The following works with a previously annotated VCF, without installing VEP. Use normalized biallelic variants with unique IDs on autosomes 1–22. Provide the same ID, chromosome and position in the dosage matrix. Code ALT as EA and REF as NEA.

~~~json
{
  "tasks": ["functional_masks", "burden"], "build": "GRCh38",
  "vep_vcf": "data/annotated.vcf.gz", "canonical_only": true,
  "mask_types": ["lof_hc", "missense", "lof_or_missense"],
  "dosage": "data/dosage.tsv", "burden_pheno": "data/y.tsv",
  "burden_model": "linear", "burden_max_eaf": 0.01
}
~~~

The parser reads CSQ fields by header name. It accepts PASS or unfiltered records, requires Gene, Consequence and ALLELE_NUM=1, and by default requires CANONICAL=YES. HC requires LoF=HC and an empty LoF_filter. Missense and synonymous use their exact Sequence Ontology consequences. The union removes duplicate memberships. Inspect `mask_members.tsv` and `variant_sets.tsv` before interpreting `burden.tsv`.

For live offline annotation add `vep` to tasks, remove `vep_vcf` and set `input_vcf`, `vep_cache_version` (integer matching your installation) and `use_loftee`. Configure the following on the host. With LOFTEE disabled use only missense or synonymous masks.

| Environment | Required resource |
| --- | --- |
| `HGA_VEP` | VEP executable if outside PATH |
| `HGA_VEP_CACHE` | Root above homo_sapiens/RELEASE_BUILD/info.txt |
| `HGA_LOFTEE_PLUGIN` | Trusted GRCh38 LoF.pm and companion modules |
| `HGA_LOFTEE_ANCESTOR` | Ancestral FASTA plus .fai and .gzi when compressed |
| `HGA_LOFTEE_GERP` | Matching GERP bigWig |
| `HGA_LOFTEE_CONSERVATION` | LOFTEE conservation database |

The plugin path is GRCh38-only. Cache metadata is hashed, not every cache shard. Archive the matching cache, plugin dependencies and FASTA provenance separately. Treat annotated VCFs as sensitive.
