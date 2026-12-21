# Reference management

[中文](REFERENCE-MANAGER.md) · [Home](../README.md)

~~~sh
python start.py refs --question "SMR and coloc"
python start.py refs --study my-study
python start.py refs --study my-study --download --budget-mib 512
python start.py run my-study --prepare-references --reference-budget-mib 512
~~~

Use one workspace for related studies. Start with inspection and read each status before allowing downloads. Reference discovery uses explicit study paths first. Missing declared files block execution. Use repeated `--task` options for exact names when a keyword request is ambiguous. The planner checks presence and compatibility declarations. Each analysis checks data values at runtime.

## Local resource index

Store `reference_library.json` at the workspace root. All paths must resolve within it. Duplicate compatible entries require explicit selection. LD matches assembly and ancestry. Never substitute an LD panel for the study cohort.

~~~json
[
  {"role":"ld_panel","path":"references/GRCh38/EAS/panel","build":"GRCh38","ancestry":"EAS"},
  {"role":"gctb_ldm","path":"references/GRCh38/EAS/panel.ldm.shrunk","build":"GRCh38","ancestry":"EAS"},
  {"role":"clinvar_vcf","path":"references/clinvar/GRCh38/clinvar.vcf.gz","build":"GRCh38"},
  {"role":"gmt","path":"references/custom.gmt"},
  {"role":"cpic_catalogue","path":"references/cpic_gene-drug_pairs.xlsx"}
]
~~~

SMR and COJO require matching BED/BIM/FAM. SBayesR accepts a supported GCTB prefix with .info and .bin. LDSC has separate combined LD score prefixes. Supply external VEP caches, sparse GRMs, cohort files and annotation resources separately. They are outside the public download catalog.

## Downloads and privacy

Approved public assets use fixed HTTPS URLs, size limits and SHA-256. Default budget is 512 MiB, configurable from 1 to 4096 MiB. Verified assets in `.hga-reference-cache/` are reusable. Invalid cache files stop automatic replacement. HGA does not rewrite study JSON. Review source terms and provenance before reuse.

- `bench_geuvadis` and `bench_pbmc` identify development examples. GCTA and GCTB teaching panels never become production LD automatically.
- Supply current ClinVar files locally. A directory link is separate from a verified asset. CPIC downloads are snapshot-checked. On checksum drift, inspect the new source and use an approved local workbook.
- Existing gsMap results can be plotted without a resource download. A new spatial analysis requires upstream references.
- MCP `prepare_references` omits local paths. Set `allow_public_download` only after authorization. Keep human data and file contents local.
