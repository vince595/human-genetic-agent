# Changelog

## v0.3.0 — private research preview
- Added `burden` for rare allele dosage regression and carrier Fisher tests with explicit set membership, allele checks, per-variant QC, skipped-set reasons and BH adjustment.
- Added optional `rvtests` for indexed VCFs with CMC, Zeggini and exactCMC. Includes a checksum-pinned installer for Windows x64 and Linux x86-64, registered inputs, local logs and result checks.
- Run `python start.py demo --burden` and `python start.py run demo-burden-cc` for the synthetic examples. See docs/BURDEN.md for the study schema, assumptions and integration checks.
- Added version reporting, duplicate study key rejection, model-aware planning and configuration drift reporting. Unified PLINK dependency planning and updated CLI, HTTP, MCP and release validation.

## v0.2.7 — private research preview
- Added task-derived and bilingual keyword-based reference planning for all twenty registered workflows and selected standalone recipes.
- Added declared-path checks, a workspace resource index, a checksum-verified local-first public asset cache, and read-only cache reuse during normal analysis.
- Added `refs`, optional prefetch on `run`, and the `prepare_references` MCP tool. Public teaching examples are isolated from production LD; sensitive study inputs are never substituted or uploaded.

## v0.2.6 — private research preview
- Added local short-fragment human reference-window alignment with Biopython; ambiguous alignments are not reported as unique.
- Added exact `CHROM/POS/REF/ALT` ClinVar matching for biallelic human germline SNVs in matching declared reference builds. No genotypes or sample IDs in the evidence table.
- Added read-only CPIC public catalogue lookup using a local workbook or an explicitly requested public download. No patient data, treatment or dose output.
- One bundled Skill, three MCP tools and twenty registered study actions. No perturbation-design integration.

## v0.2.5 — private research preview
- Save matched-variant regional association plots with SMR/HEIDI and coloc posterior summaries.
- Plot official gsMap spot-level spatial LDSC results with explicit orientation and spot-ID matching; export PNG, PDF and SVG for both new figures and the existing GWAS/cis-QTL plots.
- Add local GMT enrichment and aggregate annotation QC, plus explicitly opt-in public NCBI human-gene and PubMed lookups.
- Fix the runtime version label. One bundled Skill, three MCP tools and eighteen registered analysis actions. Unreviewed upstream agents, clinical guidance and perturbation design are not bundled.

## v0.2.4 — private research preview

- Added official gsMap 1.73.8 as a local, opt-in integration for GWAS and spatial transcriptomics. No bgsmap or rare-variant burden support was added.
- Added `hga gsmap install`, `hga gsmap check` and `hga gsmap run -- …` on Linux x86-64, including Windows via x86-64 WSL2. Uses a separate CPU environment and does not download reference data.
- Added unit coverage for command forwarding and an Ubuntu upstream installation/CLI and synthetic summary-format check. No full spatial GWAS result is claimed by a CLI smoke test. The bundled Skill and registered MCP action counts are unchanged.

## v0.2.3 — private research preview

- Added direct official Linux GCTA 1.95.4 and OSCA 1.22 access via `hga native`, including the pinned supplemental OSCA runtime libraries.
- Verified additional GCTA functionality on synthetic inputs: sparse GRM, quantitative fastGWA, bivariate GREML, HE regression and PCA. Binary fastGWA-GLMM was not validated (local timeout).
- Verified OSCA BOD conversion, ORM, OREML, MOA and MOMENT on synthetic inputs. Full functionality and scientific results are not inferred from smoke tests.
- Documented Windows, macOS and Linux core installation, optional external backends, isolated single-cell setup, one agent Skill and three MCP tools.
- Fixed clean CI builds by letting pip provision the wheel's declared build dependencies in an isolated build environment.
- Package contains only allowlisted source and its wheel. No data, third-party executables, clinical claims or PyPI publication.
