# GCTA conditional and joint analysis

The registered `cojo` action runs GWAS QC, exports `gwas.ma` and invokes [GCTA-COJO](https://yanglab.westlake.edu.cn/software/gcta/#COJO). Use a PLINK BED/BIM/FAM reference with matching population and genomic build. Set `HGA_GCTA64` to the executable if it is outside the normal tool search path.

| `cojo_mode` | Question | GCTA options | Primary result |
| --- | --- | --- | --- |
| `select` (default) | Which signals pass stepwise selection? | `--cojo-slct --cojo-p 5e-8` | `cojo.jma.cojo` |
| `joint` | What are the effects when the specified variants are fitted together? | `--cojo-joint` with optional `--extract` | `cojo.jma.cojo` |
| `conditional` | What remains after conditioning on a prespecified variant set? | `--cojo-cond` | `cojo.cma.cojo` and `cojo.given.cojo` |

## Example

Save the following as `workspace/studies/conditional.json`. The file `workspace/locus/leads.txt` contains one unique SNP ID per line, without a header. Each must occur in both the summary and LD reference.

~~~json
{
  "tasks": ["cojo"],
  "summary": "locus/summary.tsv.gz",
  "build": "GRCh38",
  "ancestry": "EAS",
  "ld_build": "GRCh38",
  "ld_ancestry": "EAS",
  "bfile": "ld/eas",
  "cojo_mode": "conditional",
  "cojo_snps": "locus/leads.txt",
  "cojo_collinear": 0.9
}
~~~

~~~sh
hga --root workspace plan conditional
hga --root workspace run conditional
~~~

For selection, remove `cojo_snps`, set `cojo_mode` to `select`, and optionally set `cojo_p` between zero (exclusive) and 0.05. A successful GCTA run explicitly reporting zero selected SNPs produces zero output rows. A missing table without that log message is a failure.

For joint fitting, use `joint` and a small prespecified list. Omitting `cojo_snps` fits all shared variants. Use fewer fitted variants than LD reference participants. HGA checks the actual fitted IDs when a list is supplied. GCTA allows `cojo_collinear` from 0.01 through 0.99, with default 0.9. This controls handling of collinearity and is distinct from a pairwise LD clumping threshold.

## Interpretation

Check the matched SNP count, effect-allele frequency discrepancies and GCTA logs. Inspect `bJ`, `bJ_se` and `pJ` for joint estimates. For conditional analyses, `cojo.given.cojo` must match the requested adjustment set. The remaining variants have `bC`, `bC_se` and `pC`, with all three sometimes recorded as `NA` for collinearity. HGA counts these as unestimated and requires at least one estimable test. The estimates depend on LD accuracy. Independent association signals do not establish causality.

See [GCTA's option checks](https://github.com/JianYang-Lab/GCTA/blob/main/main/option.cpp), [native COJO outputs](https://github.com/JianYang-Lab/GCTA/blob/main/main/joint_meta.cpp) and [Yang et al. 2012](https://doi.org/10.1038/ng.2213).
