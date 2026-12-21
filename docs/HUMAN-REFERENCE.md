# Human reference tools

[中文](HUMAN-REFERENCE.zh-CN.md) · [Home](../README.md)

These tools are for research use. Do not upload participant FASTA/VCF files to third-party models. For work through MCP only authorize local files registered inside the workspace. HGA does not infer disease, therapy, dose, metabolizer status, or design genetic perturbations.

## Map a human short fragment inside one reference window

```bash
python start.py research align-human --query query.fa --reference region.fa --region chr17:1001-1100 --build GRCh38
```

Use one unambiguous DNA FASTA record per file. Extract a plus-strand window from your trusted human assembly; the first identifier in the reference must be exactly `>GRCh38:chr17:1001-1100` for this example, with the corresponding 100 bases. HGA checks the label and length, not the authenticity of the reference sequence. Uses [Biopython PairwiseAligner](https://biopython.org/docs/latest/Tutorial/chapter_pairwise.html) and tests both strands; ties are ambiguous. This is not whole-genome mapping, sequence design or MAPQ. Windows span 20–20,000 bases; queries 20–5,000 bases; the product is capped at 15 million DP cells. Coordinates are 1-based inclusive. The registered `human_align` task needs `query_fasta`, `reference_fasta`, `reference_region` and `build`; outputs stay local.

## Add exact ClinVar evidence to raw human VCF records

```bash
python start.py research annotate-vcf --vcf study.vcf.gz --clinvar-vcf clinvar_GRCh38.vcf.gz --build GRCh38 --out clinvar-QC
```

Download the correct local [ClinVar VCF](https://www.ncbi.nlm.nih.gov/clinvar/docs/downloads/). Both inputs must have matching explicit GRCh37/GRCh38 headers (`##reference` or `##assembly` with a recognized alias). If the caller wrote a local FASTA path instead of a build, verify the assembly against its real reference and add the matching build declaration to a separate VCF copy; do not guess. Supports up to 100,000 query records per run; locally subset a large VCF using existing tools. Unmatched and unsupported records are counted. Supports only exact eligible 1-based chromosome, position, REF and ALT of primary nuclear biallelic SNVs. No liftover, normalization, strand inversion, indel/symbolic/multiallelic interpretation or transcript-effect prediction. Uses the source's germline evidence labels, including review status; a match is not a diagnosis, and absence is not evidence of benignity. Writes a new local evidence TSV and hash manifest, never alters the input and does not copy sample IDs or genotypes. The report still contains individual variant positions and must be treated as potentially sensitive. The registered `clinvar_annotate` task uses `input_vcf`, `clinvar_vcf` and `build`, returning only aggregate counts to MCP.

## Find public CPIC guidelines, not personal recommendations

```bash
python start.py research cpic --gene CYP2D6 --drug codeine --fetch-public
```

Use a public gene symbol and generic drug name only. This is not a workflow for selecting whether someone should take codeine or any other medication. `--fetch-public` checks the shared workspace cache and downloads the approved snapshot of the [public CPIC gene-drug workbook](https://files.cpicpgx.org/data/report/current/pair/cpic_gene-drug_pairs.xlsx) only when missing. If the upstream file changes, it refuses the unverified version; the network sends no gene, drug, genotype, phenotype, VCF, or patient identifier. For an offline lookup, pass `--pairs /path/cpic_gene-drug_pairs.xlsx` instead; use the newest permitted source and retain its checksum for reproducibility. Outputs exact-match links to the official catalogue, bibliographic PMIDs, and source status when present, never dosing tables or a personalized plan. Confirm clinical decisions with the responsible clinician or pharmacist. Follow [CPIC catalogue and ClinPGx data terms](https://www.clinpgx.org/cpic/pairs).
