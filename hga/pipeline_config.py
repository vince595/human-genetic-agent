"""Shared declarations for execution, CLI discovery and resource planning."""
import os
import shutil
from pathlib import Path
from typing import Literal

from pydantic import Field

from . import bayes, fastgwa, gwama, magma, meta, metasoft, prs, twas, upstream

EXTENSIONS = (meta, prs, twas, upstream, bayes, magma, fastgwa, gwama, metasoft)
HANDLERS = {task: module for module in EXTENSIONS for task in module.TASKS}

Mask = Literal["lof_hc", "missense", "lof_or_missense", "synonymous"]


class PipelineFields(meta.Fields, prs.Fields, twas.Fields, upstream.Fields, bayes.Fields, magma.Fields, fastgwa.Fields,
                     gwama.Fields, metasoft.Fields):
    cojo_mode: Literal["select", "conditional", "joint"] = "select"
    cojo_snps: str | None = None
    cojo_p: float = Field(default=5e-8, gt=0, le=0.05, allow_inf_nan=False)
    cojo_collinear: float = Field(default=0.9, ge=0.01, le=0.99, allow_inf_nan=False)
    threads: int = Field(default=1, ge=1, le=128)
    association_pheno: str | None = None
    association_covariates: str | None = None
    phenotype_column: str = Field(default="Y", pattern=r"^[A-Za-z][A-Za-z0-9_]{0,63}$")
    test_bfile: str | None = None
    regenie_block: int = Field(default=1000, ge=1, le=100000)
    regenie_sets: str | None = None
    regenie_annotations: str | None = None
    regenie_masks: str | None = None
    set_max_maf: float = Field(default=0.01, gt=0, le=0.5, allow_inf_nan=False)
    saige_vcf: str | None = None
    saige_groups: str | None = None
    sparse_grm: str | None = None
    sparse_ids: str | None = None
    saige_chrom: int | None = Field(default=None, ge=1, le=22)
    saige_annotations: str | None = Field(default=None, pattern=r"^[a-zA-Z0-9_]+([,:][a-zA-Z0-9_]+)*$")
    vep_cache_version: int | None = Field(default=None, ge=1)
    use_loftee: bool = False
    vep_vcf: str | None = None
    mask_types: list[Mask] = Field(default_factory=lambda: ["lof_hc"], min_length=1, max_length=4)
    canonical_only: bool = True
    ldsc_sumstats: str | None = None
    ldsc_other: str | None = None
    ldsc_ref: str | None = None
    ldsc_weights: str | None = None
    scdrs_gs: str | None = None
    scdrs_cov: str | None = None
    scdrs_group: str | None = Field(default=None, pattern=r"^[A-Za-z][A-Za-z0-9_]{0,79}$")
    scdrs_controls: int = Field(default=1000, ge=100, le=10000)
    scdrs_raw: bool = True
    scdrs_source: Literal["gs", "zscore", "pval", "magma"] = "gs"
    scdrs_stats: str | None = None
    scdrs_map: str | None = None
    scdrs_trait: str | None = Field(default=None, pattern=r"^[A-Za-z][A-Za-z0-9_-]{0,79}$")
    scdrs_top: int = Field(default=1000, ge=10)
    scdrs_weight: Literal["uniform", "zscore"] = "zscore"
    scdrs_corr: str | None = Field(default=None, pattern=r"^[A-Za-z][A-Za-z0-9_]{0,79}$")
    scdrs_gene: bool = False


PIPELINES = {
    "vep": ("Offline human VEP with optional LOFTEE", [], ["input_vcf", "vep_cache_version"]),
    "functional_masks": ("VEP CSQ to allele-specific gene masks", [], ["vep_vcf"]),
    "regenie": ("REGENIE step 1 predictions and step 2 association", [],
                ["bfile", "association_pheno", "outcome_type"]),
    "saige_gene": ("SAIGE-GENE+ sparse mixed model and group tests", [],
                   ["bfile", "association_pheno", "outcome_type", "saige_vcf", "saige_chrom",
                    "saige_groups", "saige_annotations", "sparse_grm", "sparse_ids"]),
    "ldsc": ("LD Score regression for SNP heritability or genetic correlation", [],
             ["ldsc_sumstats", "ldsc_ref", "ldsc_weights", "ancestry", "ld_ancestry", "ld_build"]),
    "scdrs": ("Human scDRS disease scores and optional group analysis", [], ["h5ad", "scdrs_gs"]),
}
RESOURCES = {
    **{key: value for ext in EXTENSIONS for key, value in ext.RESOURCES.items()},
    "cojo_snps": "List of conditioning SNPs or joint-model markers, one ID per line",
    "association_pheno": "FID IID and one selected trait column",
    "association_covariates": "FID IID followed by numeric covariates",
    "test_bfile": "Optional step 2 PLINK BED/BIM/FAM prefix",
    "regenie_sets": "REGENIE set list",
    "regenie_annotations": "REGENIE variant annotations",
    "regenie_masks": "REGENIE mask definitions",
    "saige_vcf": "Single chromosome VCF.gz and adjacent CSI index",
    "saige_groups": "SAIGE group definitions",
    "sparse_grm": "SAIGE sparse GRM in Matrix Market format",
    "sparse_ids": "Ordered sparse GRM sample identifiers",
    "vep_vcf": "Biallelic VCF with VEP CSQ annotations",
    "ldsc_sumstats": "Munged LDSC summary statistics",
    "ldsc_other": "Second munged summary for genetic correlation",
    "ldsc_ref": "Combined LD score prefix with M_5_50",
    "ldsc_weights": "Combined regression weight LD score prefix",
    "scdrs_gs": "Human TRAIT / GENESET .gs table",
    "scdrs_map": "One-to-one GENE and SYMBOL mapping from MAGMA IDs to H5AD gene names",
    "scdrs_stats": "Gene by trait TSV of P values or Z scores",
    "scdrs_cov": "Cell-indexed scDRS covariates",
}
EXTERNAL = {"vep": "vep", "regenie": "regenie", "saige_gene": "Rscript",
            "ldsc": "ldsc", "scdrs": "scdrs"}
REG_SET = ("regenie_sets", "regenie_annotations", "regenie_masks")


def requirements(study, steps, registry):
    """Map inputs to consumers, replacing only explicitly authorized upstream products."""
    fields = {}
    for step in steps:
        keys = list(registry[step][2])
        if step == "gwas" and study.summary_from:
            keys.remove("summary")
        if step == "cojo" and (study.cojo_mode == "conditional" or study.cojo_snps):
            keys.append("cojo_snps")
        if step == "functional_masks" and "vep" in steps and not study.vep_vcf:
            keys.remove("vep_vcf")
        if step == "burden" and "functional_masks" in steps and not study.variant_sets:
            keys.remove("variant_sets")
        if step in ("regenie", "saige_gene") and study.association_covariates:
            keys.append("association_covariates")
        if step == "regenie":
            if study.test_bfile:
                keys.append("test_bfile")
            if any(getattr(study, k) for k in REG_SET):
                keys.extend(REG_SET)
        if step == "ldsc" and study.ldsc_other:
            keys.append("ldsc_other")
        if step == "scdrs" and study.scdrs_source != "gs":
            keys.remove("scdrs_gs")
            if study.scdrs_source == "magma":
                keys.extend(["scdrs_map", "scdrs_trait"])
            else:
                keys.append("scdrs_stats")
        if step == "scdrs" and study.scdrs_cov:
            keys.append("scdrs_cov")
        if step in ("cis_qtl", "rvtests", "burden") and study.covariates:
            keys.append("covariates")
        if step in ("greml", "bayes", "fastgwa") and study.qcovar:
            keys.append("qcovar")
        for key in keys:
            fields.setdefault(key, []).append(step)
    return fields


def extra_checks(study, steps, binaries, paths, errors):
    """Only operator-controlled environment variables may select executable scripts."""
    def external(key, name, dest):
        candidate = os.getenv(key)
        if not candidate or not Path(candidate).is_file():
            errors.append(f"Set {key} to an existing local file")
        else:
            dest[name] = Path(candidate).resolve()

    for task in ("ldsc", "scdrs"):
        if task in steps and os.getenv(f"HGA_{task.upper()}_PYTHON"):
            key = f"HGA_{task.upper()}_PYTHON"
            binary = shutil.which(os.getenv(key))
            if binary:
                binaries[task + "_python"] = str(Path(binary).absolute())
            else:
                errors.append(f"Invalid {key}")
    if "cojo" in steps and study.cojo_mode == "select" and study.cojo_snps:
        errors.append("cojo_snps requires conditional or joint mode")
    if "gwas" in steps and study.summary_from:
        if study.summary_from not in steps or study.summary:
            errors.append("Register summary_from as a task and omit the separate summary")
        if study.meta_scheme != "stderr" or study.meta_overlap != "independent":
            errors.append("Only independent cohort effects with BETA and SE can feed gwas")
    if "scdrs" in steps:
        if study.scdrs_source == "magma" and "magma" not in steps:
            errors.append("Register magma for scdrs_source=magma")
        if (study.scdrs_source != "gs" and study.scdrs_gs
                or study.scdrs_source in {"gs", "magma"} and study.scdrs_stats):
            errors.append("Multiple scDRS inputs. Select one source")
    if "saige_gene" in steps:
        for i in (1, 2):
            external(f"HGA_SAIGE_STEP{i}", f"saige_step{i}", binaries)
        if study.saige_vcf and not study.saige_vcf.endswith(".vcf.gz"):
            errors.append("SAIGE requires .vcf.gz plus .csi")
    if "vep" in steps:
        cache = os.getenv("HGA_VEP_CACHE")
        version = f"{study.vep_cache_version}_{study.build}"
        info = Path(cache) / "homo_sapiens" / version / "info.txt" if cache else None
        if not info or not info.is_file():
            errors.append("Set HGA_VEP_CACHE to the matching human VEP cache root with info.txt")
        else:
            paths["vep_cache_info"] = info.resolve()
        if study.use_loftee:
            if study.build != "GRCh38":
                errors.append("The configured LOFTEE integration requires GRCh38")
            external("HGA_LOFTEE_PLUGIN", "LoF.pm", binaries)
            if "LoF.pm" in binaries and binaries["LoF.pm"].name != "LoF.pm":
                errors.append("HGA_LOFTEE_PLUGIN must point to LoF.pm")
            for key in ("ANCESTOR", "GERP", "CONSERVATION"):
                external("HGA_LOFTEE_" + key, "loftee_" + key.lower(), paths)
            for key in ("loftee_ancestor", "loftee_gerp", "loftee_conservation"):
                if key in paths and "," in str(paths[key]):
                    errors.append("LOFTEE paths cannot contain commas")
            if "loftee_ancestor" in paths:
                for ext in ([".fai", ".gzi"] if paths["loftee_ancestor"].suffix == ".gz" else [".fai"]):
                    idx = Path(str(paths["loftee_ancestor"]) + ext)
                    if idx.is_file():
                        paths["loftee_ancestor" + ext] = idx
                    else:
                        errors.append("Missing LOFTEE ancestor index " + ext)
    if "functional_masks" in steps:
        if len(set(study.mask_types)) != len(study.mask_types):
            errors.append("Duplicate functional mask")
        if "vep" in steps and study.vep_vcf:
            errors.append("Select either registered annotation or pre-annotated VCF")
        if "vep" in steps and not study.use_loftee and set(study.mask_types) & {"lof_hc", "lof_or_missense"}:
            errors.append("HC masks require use_loftee")
        if "burden" in steps and study.variant_sets:
            errors.append("Remove variant_sets when using generated masks")
    if "ldsc" in steps and study.ldsc_other and paths.get("ldsc_sumstats") == paths.get("ldsc_other"):
        errors.append("Genetic correlation requires distinct studies")
    for key in binaries:
        binaries[key] = str(binaries[key])
