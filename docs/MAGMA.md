# MAGMA gene, gene-set and gene-property tests

Use `magma` to ask whether a gene harbors more GWAS association signal than expected given local LD. Use `magma_sets` to compare a prespecified gene set with the remaining genes, or `magma_property` to regress gene association scores on quantitative properties such as tissue expression. Both downstream actions request the same gene-level results and gene correlations. HGA runs the common steps once.

Install [MAGMA v1.10](https://github.com/cadeleeuw/MAGMA) separately, following the author's terms. Add `magma` to PATH or set `HGA_MAGMA` to the executable. See the [reference manual](https://github.com/cadeleeuw/MAGMA/blob/main/documentation/manual_v1.10.pdf) and [method paper](https://doi.org/10.1371/journal.pcbi.1004219). Supply the PLINK reference and gene coordinates locally. Verify the coordinates against the intended build, including the gene location file itself. The public 1000 Genomes references listed by the author use build 37.

## Study registration

Save this example as `workspace/studies/pathways.json` and replace the paths and metadata with your own.

```json
{
  "tasks": ["magma_sets", "magma_property"],
  "build": "GRCh37", "ancestry": "EUR",
  "ld_build": "GRCh37", "ld_ancestry": "EUR",
  "summary": "gwas/trait.tsv",
  "bfile": "ld/EUR",
  "magma_gene_loc": "ref/NCBI37.3.gene.loc",
  "magma_window_kb": 0,
  "magma_sets": "ref/pathways.sets",
  "magma_covar": "ref/properties.tsv",
  "magma_condition": "MEAN",
  "magma_direction": "both"
}
```

```bash
hga plan pathways
hga run pathways --tasks magma
hga run pathways
```

The second command runs the gene analysis alone. The final command creates a new run with both downstream tests. If only gene associations are needed, register `"tasks": ["magma"]` and omit the set and property fields.

## Inputs and assumptions

- Use an unfiltered, harmonized autosomal GWAS table with `SNP CHR POS EA NEA EAF BETA SE P N`. For a case-control GWAS supply log odds ratios and the total per-variant sample count. MAGMA reads `N` as an integer for each SNP. Version 1.10 drops variants with N below 50 under its default settings.
- The LD panel requires a matching BED/BIM/FAM trio. HGA checks overlapping IDs, coordinates, alleles, declared ancestry, build and observed allele frequency differences. It disables implicit loading of adjacent SNP synonyms. Reconcile identifiers before analysis.
- Gene coordinates are whitespace-delimited rows without a header. The first four fields are unique gene ID, chromosome, start and stop. Optional strand and symbol columns may follow. The default maps variants inside gene boundaries. A positive `magma_window_kb` extends each side equally.
- The gene-set file has one set per line without a header, for example `PATHWAY_A 101 203 517`. Use precisely the gene identifiers in the location file. The default competitive test is one-sided for positive enrichment.
- The property table has a header with gene ID in the first column followed by complete numeric variables. A variable named by `magma_condition` is included as an adjustment variable in each property model and omitted from the output. The remaining variables are tested individually. Omit this option to adjust only for MAGMA's internal covariates. Prespecify `both`, `pos` or `neg` for the property test direction.

Example property file with two predictors and across-tissue mean expression as the adjustment variable.

```tsv
GENE	CORTEX	LIVER	MEAN
101	1.42	2.18	1.67
203	3.01	0.75	1.54
517	2.03	3.15	2.81
```

## Reading results

| Action | Native output | HGA table |
| --- | --- | --- |
| `magma` | `annotation.genes.annot`, `magma.genes.out`, `magma.genes.raw` | `magma.tsv` |
| `magma_sets` | `magma_sets.gsa.out` | `magma_sets.tsv` |
| `magma_property` | `magma_property.gsa.out` | `magma_property.tsv` |

HGA uses the SNP-wise mean model. Gene `ZSTAT` reflects association strength. Its sign does not indicate upregulation or downregulation of expression. HGA adds `Q_BH` separately across each table of completed tests. Define a broader correction family if the analysis spans multiple traits, annotation windows or collections. Check the number of mapped SNPs, analyzed genes, matched set members and any exclusions in MAGMA's logs.

For cell-level follow-up, register `magma` and `scdrs` together with `scdrs_source` set to `magma`. Supply `scdrs_trait`, `h5ad` and a `scdrs_map` table with unique `GENE` and `SYMBOL` columns. Ensure symbols match expression feature names and inspect the mapped and unmapped counts.

## Reproducing the integration check

Set `HGA_MAGMA` to your installed binary and run `python -m pytest tests/test_magma.py -k native`. The synthetic fixture covers annotation of 1,000 markers, gene tests for 200 genes, two competitive set tests and one property test conditional on a second variable. It checks an expected set P value and verifies the run manifest. It tests software interoperability only.
