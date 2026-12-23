# LD Score regression and scDRS

[中文](SCORES.zh-CN.md) · [Home](../README.md)

LDSC analyzes genome-wide summary statistics. scDRS scores individual cells against a trait gene set. They have different inputs and statistical units. HGA runs them as independent registered actions. Deriving genes from a GWAS requires a separate, documented gene mapping and selection procedure.

## LDSC · h² / rg

[Input preparation](https://github.com/bulik/ldsc/wiki/Heritability-and-Genetic-Correlation) · [Python 3 implementation](https://github.com/CBIIT/ldsc)

Run HGA with its own Python 3.12 environment. Keep LDSC in a separate environment. The following Linux setup matches the regression code tested in CI. Full upstream utilities may require further dependencies.

~~~sh
git clone https://github.com/CBIIT/ldsc.git ldsc-src
git -C ldsc-src checkout 1f09cf0c5e61a38a281016fefcc1e0583cc78402
python3.10 -m venv .ldsc
.ldsc/bin/python -m pip install numpy==1.23.5 pandas==1.5.3 scipy==1.10.1 bitarray==2.9.2 nose
export HGA_LDSC="$PWD/ldsc-src/ldsc.py"
export HGA_LDSC_PYTHON="$PWD/.ldsc/bin/python"
~~~

Use pre-munged, genome-wide, unselected summaries with unique SNP, A1, A2, signed Z and positive N. Use the same build and compatible ancestry for both traits and reference files. Align alleles and check sample sizes before running. Do not use lead-only associations.

~~~json
{
  "tasks": ["ldsc"], "build": "GRCh38", "ancestry": "EAS",
  "ld_build": "GRCh38", "ld_ancestry": "EAS",
  "ldsc_sumstats": "data/a.sumstats.gz",
  "ldsc_ref": "refs/eas", "ldsc_weights": "refs/eas"
}
~~~

The wrapper uses the single combined prefix format (`--ref-ld` and `--w-ld`). For this example provide `refs/eas.l2.ldscore.gz` and `refs/eas.l2.M_5_50`. The weights prefix only needs its LD score file. A directory of chromosome-specific files is not a combined prefix. Take matching scores and the corresponding marker count from the same reference release.

One input selects observed-scale h². Add `"ldsc_other": "data/b.sumstats.gz"` to select cross-trait rg. Check `ldsc.tsv`, intercept, standard errors, merged SNP counts and warnings in `ldsc.log`. The plot uses estimate ±1.96 SE. Do not interpret an unstable estimate as evidence of shared mechanisms. Liability-scale conversion and partitioned LDSC are outside this interface.

## scDRS

[CLI reference](https://martinjzhang.github.io/scDRS/reference_cli.html) · [Upstream code](https://github.com/martinjzhang/scDRS)

~~~sh
python3.12 -m venv .scores
.scores/bin/python -m pip install 'numpy<2' 'pandas<3' 'anndata==0.11.4' 'scanpy==1.11.5' 'scdrs==1.0.2'
export HGA_SCDRS="$PWD/.scores/bin/scdrs"
export HGA_SCDRS_PYTHON="$PWD/.scores/bin/python"
~~~

On Windows the equivalent paths are `.scores\Scripts\scdrs` and `.scores\Scripts\python.exe`. Set both through PowerShell environment variables. Keep this environment separate from the Scanpy PBMC benchmark.

~~~json
{
  "tasks": ["scdrs"], "h5ad": "data/cells.h5ad", "scdrs_gs": "data/traits.gs",
  "scdrs_raw": true, "scdrs_controls": 1000, "scdrs_group": "cell_type"
}
~~~

- Use QCed human AnnData. Use unique cell IDs and matching human gene symbols in var_names. X must contain raw counts when `scdrs_raw` is true. For a preprocessed log-normalized matrix set it to false. HGA disables additional upstream filtering.
- Use a tab-separated .gs file headed `TRAIT` and `GENESET`. Each row contains a safe trait name and at least ten distinct comma-separated genes, optionally weighted as `GENE:weight`. Check overlap after matching. Optional `scdrs_cov` is a tab-separated cell-by-covariate table with cell IDs as its index.
- Omit `scdrs_group` for score-only analysis. Otherwise use an existing obs column. HGA requests normalized control scores, then runs `perform-downstream`. Retaining controls increases storage with cell count × controls × traits.
- Inspect `scdrs.tsv` and `scores/`. BH on cell pval is per trait. The downstream group association and heterogeneity tests have their own Monte Carlo P values. Account for donor dependence and multiple groups in inference.

## From GWAS statistics to single cells

The existing `scdrs` action accepts one gene-set source. The default `gs` consumes a local `scdrs_gs`. Set `scdrs_source` to `pval` or `zscore` and supply `scdrs_stats` for an existing gene-by-trait table headed `GENE` followed by named traits. Use human symbols shared with the expression matrix. For either table, the adapter calls `scdrs munge-gs` before scoring.

To start with GWAS data, explicitly register [MAGMA](MAGMA.md) and set `scdrs_source` to `magma`. Supply a tab-delimited, one-to-one `GENE SYMBOL` map with MAGMA IDs and the human symbols used by the H5AD file. HGA reports mapped and dropped genes. Inspect the overlap with genes expressed in the target cells before interpreting scores.

~~~json
{
  "tasks": ["magma", "scdrs"],
  "build": "GRCh37", "ancestry": "EAS",
  "ld_build": "GRCh37", "ld_ancestry": "EAS",
  "summary": "gwas/trait.tsv.gz", "bfile": "ld/eas",
  "magma_gene_loc": "genes/GRCh37.loc",
  "h5ad": "cells/data.h5ad", "scdrs_source": "magma",
  "scdrs_map": "genes/id_to_symbol.tsv", "scdrs_trait": "Trait",
  "scdrs_top": 1000, "scdrs_weight": "zscore",
  "scdrs_group": "cell_type", "scdrs_corr": "pseudotime", "scdrs_gene": true
}
~~~

In this study `--tasks scdrs` resolves GWAS QC, MAGMA and scDRS in order. MAGMA gene Z statistics are mapped before `munge-gs`. Choose `uniform` or `zscore` gene weights and the maximum number of genes. Inspect `gene_stats.tsv` and `derived.gs`. Optional `scdrs_corr` names one continuous variable in `obs`. `scdrs_gene` requests correlations between expression and scores. Correlations with genes already used in a score can reflect how that score was constructed. Keep cell-level and donor-level evidence separate.
