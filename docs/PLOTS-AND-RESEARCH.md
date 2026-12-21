# Figures and research helpers · v0.2.6

## SMR/coloc regional evidence

A registered run containing `smr` and/or `coloc` writes `regional.png`, `regional.pdf` and `regional.svg` to its run directory. It plots GWAS and nominal cis-QTL on the same chromosome-position axis for allele-harmonized SNPs, marks the SMR instrument, and shows SMR/HEIDI P and coloc H0–H4 when present. This is not LD coloring, fine-mapping or proof of mediation. Missing HEIDI remains missing. Default plot selection is highest H4 among jointly tested features when both results overlap; otherwise highest available H4 or the smallest SMR P in an SMR-only run. Set `regional_feature` in the study manifest to select the feature explicitly.

To replot an existing HGA run without modifying its audit trail:

```bash
python start.py plot-region --run-dir results/runs/YOUR_RUN --feature YOUR_FEATURE --out figures/region
```

## Official gsMap 1.x spatial enrichment

```bash
python start.py plot-spatial --results sample_trait.csv.gz --coords sample.h5ad --out figures/spatial --score p
```

Input is the upstream `spatial_ldsc/<sample>_<trait>.csv.gz` table (`spot,beta,se,z,p`); select `p`, `beta` or `z`. Coordinates come from the H5AD `obs_names` / `obsm['spatial']`, or a TSV/CSV with `spot,x,y`. Use one sample per plot; exact spot IDs are joined without suffix stripping. By default unusual mismatches fail instead of being silently dropped. Use `--allow-unmatched-results` only for an intentional subset. Gray spots have locations but no result. The color scale for `p` is the negative log10 of nominal one-sided P, not adjusted significance or signed enrichment. Choose `beta` or `z` for direction. Default orientation preserves the coordinate convention; use `--orientation image` to invert the displayed y-axis, `flip-x` for x, or `flip-both` for both. Confirm orientation against the original tissue image or landmarks. Coordinate data itself is never rewritten. The HGA plotting entry point works with existing results without running upstream gsMap.

For CLI/MCP registered use, create a workspace study configuration such as:

```json
{"tasks":["spatial_plot"],"spatial_results":"data/sample_trait.csv.gz","spatial_coords":"data/sample.tsv","spatial_score":"beta","spatial_orientation":"data"}
```

Files are local to the workspace. The operator must permit the host to read them before use. The SVG keeps text editable and uses the viewing system's font. For illustration editing use SVG or PDF; large spatial point clouds can yield large vector files.

## Research utilities

```bash
hga research gene BRCA1 --allow-public-lookup
hga research literature BRCA1 --allow-public-lookup
hga research enrich --genes query.txt --background tested.txt --gmt gene_sets.gmt
hga research annotation-qc --json upstream.json.gz --build GRCh38
```

- Public lookup uses [NCBI E-utilities](https://eutilities.github.io/site/Reference_Guide/a_reference/). Confirm the single public gene symbol with the operator before calling. Never pass records, sample IDs, free text or sequences. The gene result matches an exact human symbol; PubMed search outputs public citations, not factual conclusions or exhaustive coverage.
- Local GMT analysis runs one-sided hypergeometric overrepresentation with BH across tested sets. Provide the tested gene background, not all known genes by default. Inputs must use one canonical symbol system. As registered task `gene_set_enrichment`, declare `gene_list`, `gene_background` and `gmt`. Detailed hits stay in the local output report file; transports return aggregate counts.
- As registered task `annotation_qc`, declare `annotated_json` and `build`. It summarizes annotation presence in previously produced Nirvana JSON, capped at 32 MiB decompressed, and never outputs genotypes or individual IDs. It does not run Nirvana, annotate a raw VCF or give clinical interpretation. Use the [upstream JSON schema](https://illumina.github.io/NirvanaDocumentation/introduction/parsing-json/) to confirm provenance and genome build.

## Coverage versus reference agents

| Reference | Present in HGA | Not integrated |
| --- | --- | --- |
| [GenomAgent](https://github.com/kimia-abedini/genomagent) | public human gene and chromosome lookup, bounded human-reference sequence mapping; existing opt-in public rsID lookup | multi-agent question answering, cross-database consensus, genome-wide alignment |
| [GenoMAS](https://github.com/Liu-Hy/GenoMAS) | registered expression/QTL/Scanpy workflows | open-ended agent-generated code execution |
| [ClawBio](https://github.com/ClawBio/ClawBio) | narrow opt-in public rsID query; existing PLINK/GCTA analysis tools | other upstream Skills and personalized drug guidance; HGA provides only a public CPIC catalogue index |
| [NCBI GeneAgent](https://github.com/ncbi-nlp/GeneAgent) | local enrichment and public PubMed retrieval | full multi-database self-verifying LLM workflow |
| [K-Dense Geneticist](https://github.com/K-Dense-AI/scientific-agents/blob/main/scientific-agents/geneticist/AGENTS.md) | HGA checks genome build, LD ancestry and harmonization; use QC/checks before interpretation | general expert persona, sequencing-artifact audit and clinical classification |
| [Nirvana](https://github.com/Illumina/Nirvana) | local annotation-QC intake; separate ClinVar evidence matching for raw human SNV VCF | Nirvana executable or full functional variant-effect prediction |
| BioDiscoveryAgent | no perturbation design | not included |

HGA ships one Skill and three MCP tools. The research command does not install arbitrary upstream agents or send local input files to an external LLM or service.
