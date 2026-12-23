# Transcriptome-wide association from summary statistics

Choose the action that matches the model resource and scientific question.

| Action | Unit tested | Required resource | Native output |
| --- | --- | --- | --- |
| `fusion` | Model on one chromosome | FUSION weight index, RDat files and chromosome-specific PLINK reference | `fusion.tsv` and, if applicable, `fusion.tsv.MHC` |
| `spredixcan` | Gene or feature in one tissue | PredictDB database and matching SNP covariance | `spredixcan.csv` |
| `smultixcan` | Joint association across tissues | Multiple database and covariance pairs plus a cross-tissue covariance file | `tissues/*.csv` and `smultixcan.tsv` |

All three run GWAS QC first. Supply a full, harmonized GWAS table with `SNP CHR POS EA NEA EAF BETA SE P N`. Use log odds ratios for case-control data. HGA removes strand-ambiguous A/T and C/G pairs, then writes signed Wald statistics as `SNP A1 A2 Z` with A1 equal to EA and Z equal to BETA divided by SE. Check whether a Wald approximation is appropriate for the GWAS model. GWAS and reference variants must share a naming scheme.

Register one example below in `workspace/studies/twas.json`. Paths in JSON are relative to the workspace. Run `hga plan twas`, inspect the resolved steps and blockers, then use `hga run twas`. The paths, genome build and ancestry shown here are examples. HGA compares declared metadata. Verify panel identity, model release, training ancestry, tissue and relevant sample overlap against the original documentation.

## FUSION

Install [FUSION](https://github.com/gusevlab/fusion_twas) and its R dependencies, including `here` and `optparse`. Retain the complete checkout. Point `HGA_FUSION_SCRIPT` to [FUSION.assoc_test.R](https://github.com/gusevlab/fusion_twas/blob/master/FUSION.assoc_test.R) and put Rscript on PATH or set `HGA_RSCRIPT`. Only use trusted RDat files. R loads these serialized objects during the analysis.

```json
{
  "tasks": ["fusion"],
  "summary": "gwas/trait.tsv",
  "build": "GRCh37", "ancestry": "EUR",
  "ld_build": "GRCh37", "ld_ancestry": "EUR",
  "twas_build": "GRCh37",
  "bfile": "ld/EUR.chr22",
  "fusion_chrom": 22,
  "fusion_weights": "weights/cortex.pos"
}
```

The PLINK prefix must end with the unpadded chromosome number. Use a whitespace-delimited index with `WGT ID CHR P0 P1`. Each WGT path starts in the index directory. HGA records the selected chromosome's weights as individual inputs. It checks the matching PLINK variants, coordinates, alleles and frequency differences. FUSION selects the model by cross-validation unless `fusion_model` is `blup`, `lasso`, `top1` or `enet`. Inspect missing statistics, imputation messages and skipped genes. MHC tests are counted separately.

## S-PrediXcan

Install [MetaXcan](https://github.com/hakyimlab/MetaXcan) in its own environment and set `HGA_METAXCAN_PYTHON` to that Python executable. Set `HGA_SPREDIXCAN_SCRIPT` to the installed [SPrediXcan.py](https://github.com/hakyimlab/MetaXcan/blob/master/software/SPrediXcan.py). Obtain model files from [PredictDB](https://predictdb.org/). Keep a database and its matching covariance from the same model release together.

```json
{
  "tasks": ["spredixcan"],
  "summary": "gwas/trait.tsv",
  "build": "GRCh38", "ancestry": "EUR",
  "ld_build": "GRCh38", "ld_ancestry": "EUR",
  "twas_build": "GRCh38",
  "predixcan_model": "models/cortex.db",
  "predixcan_covariance": "models/cortex.txt.gz",
  "metaxcan_snp_key": "varID"
}
```

The default model key is `rsid`. For `varID`, the GWAS SNP values must already match the model's variant keys. HGA checks the SQLite weights schema and expects a covariance file beginning with `GENE RSID1 RSID2 VALUE`. Compare the number of variants used and available for each model. Low coverage can make a tissue comparison misleading.

For models with the required calibration factors, supply both `metaxcan_h2` and `metaxcan_n` to request [variance calibration](https://github.com/hakyimlab/twas-inflation). Omit both to use upstream defaults. Confirm the calibrated and uncalibrated columns in the output and the assumptions behind the GWAS heritability estimate.

## S-MultiXcan

In addition to the S-PrediXcan installation, set `HGA_SMULTIXCAN_SCRIPT` to [SMulTiXcan.py](https://github.com/hakyimlab/MetaXcan/blob/master/software/SMulTiXcan.py).

```json
{
  "tasks": ["smultixcan"],
  "summary": "gwas/trait.tsv",
  "build": "GRCh38", "ancestry": "EUR",
  "ld_build": "GRCh38", "ld_ancestry": "EUR",
  "twas_build": "GRCh38",
  "multixcan_models": "models/panels.tsv",
  "multixcan_covariance": "models/joint.txt.gz",
  "metaxcan_snp_key": "varID",
  "multixcan_condition": 30.0
}
```

Use a tab-separated panel manifest. All paths start in the manifest directory. Put the databases in a single directory and use distinct file stems for tissue labels.

```tsv
model	covariance
cortex.db	cortex.txt.gz
liver.db	liver.txt.gz
```

HGA runs S-PrediXcan for each listed pair on the same GWAS. It then supplies only those models and results to S-MultiXcan. Use a cross-tissue SNP covariance matrix built for this model collection. Check the sensitivity to the condition-number cutoff, effective rank (`n_indep`), tissue count and status. Only status-zero joint tests contribute to the reported minimum P.

## Interpretation and validation

Correct across the planned family of gene, tissue and chromosome tests. A significant TWAS result alone cannot establish causal mediation. Examine regional signals, colocalization and correlated expression models before assigning mechanisms.

The automated TWAS tests check manifests, signed Z scores, argument construction, output validation and input drift using synthetic fixtures with simulated tool outputs. Replicate a published example in your own installed environment before applying these wrappers to a study. This integration covers association testing with pretrained weights. Training and downstream FUSION fine-mapping remain separate analyses.
