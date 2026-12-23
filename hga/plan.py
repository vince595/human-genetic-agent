"""Only registered study files select data and authorize analysis backends."""

import json
import os
import re
import shutil
import sys
from importlib.util import find_spec
from pathlib import Path
from typing import Literal

from pydantic import ConfigDict, Field

from .pipeline_config import (
    EXTENSIONS,
    EXTERNAL,
    HANDLERS,
    PIPELINES,
    RESOURCES,
    PipelineFields,
    extra_checks,
    requirements,
)

Build = Literal["GRCh37", "GRCh38"]
Task = Literal[
    "upstream", "fastgwa", "bayes", "sbayes", "sbayesrc", "magma", "magma_sets", "magma_property",
    "meta_ivw", "meta_random", "metal", "plink_meta", "gwama", "metasoft",
    "prs_score", "prs_sbayesr", "prs_sbayesrc", "prs_cs",
    "fusion", "spredixcan", "smultixcan",
    "vep", "functional_masks", "regenie", "saige_gene", "ldsc", "scdrs",
    "gwas",
    "cis_qtl",
    "burden",
    "rvtests",
    "align",
    "gwaslab",
    "grm",
    "greml",
    "cojo",
    "sbayesr",
    "clawbio",
    "plink",
    "convert",
    "tensorqtl",
    "smr",
    "coloc",
    "single_cell",
    "spatial_plot",
    "gene_set_enrichment",
    "annotation_qc",
    "human_align",
    "clinvar_annotate",
]


class Study(PipelineFields):
    model_config = ConfigDict(extra="forbid", strict=True, str_strip_whitespace=True)
    tasks: list[Task] = Field(min_length=1)
    build: Build | None = None
    summary: str | None = None
    dosage: str | None = None
    traits: str | None = None
    rvtests_vcf: str | None = None
    rvtests_sets: str | None = None
    rvtests_test: Literal["cmc", "zeggini", "exactCMC", "skat", "skato"] | None = None
    rvtests_max_maf: float = Field(default=0.01, gt=0, le=0.5, allow_inf_nan=False)
    variant_sets: str | None = None
    burden_pheno: str | None = None
    burden_model: Literal["linear", "fisher"] | None = None
    burden_max_eaf: float = Field(default=0.01, gt=0, le=0.5, allow_inf_nan=False)
    burden_min_variants: int = Field(default=1, ge=1)
    covariates: str | None = None
    qtl_build: Build | None = None
    window_bp: int = Field(default=1_000_000, ge=0, le=10_000_000)
    bfile: str | None = None
    pheno: str | None = None
    qcovar: str | None = None
    ancestry: str | None = None
    ld_build: Build | None = None
    ld_ancestry: str | None = None
    ldm: str | None = None
    chain_length: int = Field(default=10000, ge=2)
    burn_in: int = Field(default=2000, ge=0)
    seed: int = Field(default=17, ge=1, le=2147483647)
    rsid: str | None = Field(default=None, pattern=r"^rs[1-9][0-9]*$")
    allow_public_lookup: bool = False
    synthetic: bool = False
    outcome_type: Literal["quant", "cc"] | None = None
    outcome_sd: float | None = Field(default=None, gt=0, allow_inf_nan=False)
    h5ad: str | None = None
    donor_key: str | None = None
    cell_type_key: str | None = None
    counts_layer: str | None = None
    min_cells: int = Field(default=10, ge=1)
    regional_feature: str | None = Field(default=None, max_length=160)
    spatial_results: str | None = None
    spatial_coords: str | None = None
    spatial_score: Literal["p", "beta", "z"] = "p"
    spatial_orientation: Literal["data", "image", "flip-x", "flip-both"] = "data"
    gene_list: str | None = None
    gene_background: str | None = None
    gmt: str | None = None
    annotated_json: str | None = None
    query_fasta: str | None = None
    reference_fasta: str | None = None
    reference_region: str | None = Field(default=None, max_length=64)
    input_vcf: str | None = None
    clinvar_vcf: str | None = None


# Dependency order is also the execution order.
TASKS = {
    **{s: HANDLERS[s].TASKS[s] for s in ("meta_ivw", "meta_random", "metal", "plink_meta", "gwama", "metasoft")},
    **PIPELINES,
    "plink": ("PLINK BED to effect allele dosages", [], ["bfile"]),
    "gwas": ("Summary QC, Manhattan/QQ and COJO-format export", [], ["summary"]),
    "rvtests": (
        "RVTESTS burden, SKAT and SKAT-O on indexed VCF", [],
        ["rvtests_vcf", "rvtests_sets", "burden_pheno", "rvtests_test", "outcome_type"],
    ),
    "burden": (
        "Rare variant burden by set (linear regression or carrier Fisher test)", [],
        ["dosage", "variant_sets", "burden_pheno", "burden_model"],
    ),
    "cis_qtl": ("Covariate-adjusted nominal cis-QTL scan", [], ["dosage", "traits", "qtl_build"]),
    "align": ("Orient cis-QTL effects to GWAS alleles", ["gwas", "cis_qtl"], []),
    "convert": ("Harmonized SMR query, coloc tables and tensorQTL BED", ["align"], []),
    "tensorqtl": ("Cross-check nominal QTL estimates with tensorQTL", ["cis_qtl"], []),
    "smr": (
        "SMR BESD, single-instrument SMR and HEIDI",
        ["convert"],
        ["bfile", "ld_build", "ancestry", "ld_ancestry"],
    ),
    "coloc": ("R coloc.abf by feature", ["convert"], ["outcome_type"]),
    "single_cell": ("Scanpy QC and optional donor pseudobulk", [], ["h5ad"]),
    "gwaslab": ("GWASLab Agent basic-check and lead table", ["gwas"], []),
    "grm": ("GCTA genomic relationship matrix", [], ["bfile"]),
    "greml": ("GCTA quantitative trait GREML", ["grm"], ["pheno"]),
    "cojo": (
        "GCTA COJO stepwise selection, joint or conditional tests",
        ["gwas"],
        ["bfile", "ld_build", "ancestry", "ld_ancestry"],
    ),
    "sbayesr": ("GCTB SBayesR", ["gwas"], ["ldm", "ld_build", "ancestry", "ld_ancestry"]),
    "clawbio": ("ClawBio public GWAS lookup (network)", [], ["rsid"]),
    "spatial_plot": ("Plot gsMap spatial LDSC results as PNG/PDF/SVG", [], ["spatial_results", "spatial_coords"]),
    "gene_set_enrichment": ("Local GMT overrepresentation and BH", [], ["gene_list", "gene_background", "gmt"]),
    "annotation_qc": ("Aggregate local pre-annotated Nirvana JSON", [], ["annotated_json", "build"]),
    "human_align": ("Map one short human sequence within a declared reference window", [],
                    ["query_fasta", "reference_fasta", "reference_region"]),
    "clinvar_annotate": ("Join local human SNVs to a matching ClinVar VCF", [],
                        ["input_vcf", "clinvar_vcf"]),
    **{step: module.TASKS[step] for step, module in HANDLERS.items()},
}
TASKS["scdrs"] = TASKS.pop("scdrs")  # Optional MAGMA output is produced first.
TOOLS = {
    **{step: tool for ext in EXTENSIONS for step, tool in ext.TOOLS.items()},
    **EXTERNAL,
    "rvtests": "rvtest",
    "plink": "plink",
    "smr": "smr",
    "coloc": "Rscript",
    "gwaslab": "gwaslab-agent",
    "grm": "gcta64",
    "greml": "gcta64",
    "cojo": "gcta64",
    "sbayesr": "gctb",
    "clawbio": "clawbio",
}
SUFFIXES = {
    **{key: suffix for ext in EXTENSIONS for key, suffix in ext.SUFFIXES.items()},
    "test_bfile": [".bed", ".bim", ".fam"],
    "saige_vcf": ["", ".csi"],
    "ldsc_ref": [".l2.ldscore.gz", ".l2.M_5_50"],
    "ldsc_weights": [".l2.ldscore.gz"],
    "rvtests_vcf": ["", ".tbi"], "ldm": [".info", ".bin"], "bfile": [".bed", ".bim", ".fam"]}
FILES = {*RESOURCES, "rvtests_vcf", "rvtests_sets", "variant_sets", "burden_pheno", "summary", "dosage", "traits", "covariates", "bfile", "pheno", "qcovar", "ldm", "h5ad",
         "spatial_results", "spatial_coords", "gene_list", "gene_background", "gmt", "annotated_json", "query_fasta", "reference_fasta", "input_vcf", "clinvar_vcf"}


def executable(name: str) -> str | None:
    override = os.getenv("HGA_" + name.upper().replace("-", "_"))
    if override:
        if name in ("ldsc", "scdrs") and os.getenv(f"HGA_{name.upper()}_PYTHON") and Path(override).is_file():
            return override
        return shutil.which(override)
    # Also works when invoking .venv/python without shell activation.
    local = Path(sys.executable).parent / (name + (".exe" if os.name == "nt" else ""))
    managed = Path(sys.prefix) / "hga-tools" / local.name
    found = next((str(p) for p in (managed, local) if p.is_file()), None) or shutil.which(name)
    if not found and name == "gwaslab-agent" and find_spec("gwaslab_agent"):
        return sys.executable
    return found


def resolve_tasks(tasks: list[str]) -> list[str]:
    selected = set(tasks)
    if selected - TASKS.keys():
        raise ValueError("Unknown action")
    for task in reversed(TASKS):
        if task in selected:
            selected.update(TASKS[task][1])
    return [task for task in TASKS if task in selected]


def study_steps(study: Study, tasks: list[str]) -> list[str]:
    """Resolve optional genotype conversion before selecting any LD resources."""
    steps = resolve_tasks(tasks)
    if ("scdrs" in steps and study.scdrs_source == "magma"
            and "magma" in resolve_tasks(study.tasks)):
        steps = resolve_tasks([*steps, "magma"])
    if "gwas" in steps and study.summary_from and study.summary_from in study.tasks:
        steps = resolve_tasks([*steps, study.summary_from])
    if "burden" in steps and not study.variant_sets and "functional_masks" in study.tasks:
        steps = resolve_tasks(steps + ["functional_masks"])
    if "functional_masks" in steps and not study.vep_vcf and "vep" in study.tasks:
        steps = resolve_tasks(steps + ["vep"])
    if (
        {"cis_qtl", "burden"}.intersection(steps)
        and not study.dosage and "plink" in study.tasks and "plink" not in steps
    ):
        steps.insert(0, "plink")
    return steps


def _unique_fields(pairs):
    fields = dict(pairs)
    if len(fields) != len(pairs):
        raise ValueError("Duplicate study configuration field")
    return fields


def get_study(root: Path, name: str) -> Study:
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]{0,79}", name):
        raise ValueError("Invalid study ID")
    path = (root / "studies" / f"{name}.json").resolve()
    if not path.is_relative_to(root.resolve()) or not path.is_file():
        raise ValueError("Unknown study ID")
    return Study.model_validate(json.loads(path.read_bytes(), object_pairs_hook=_unique_fields))


def plan(root: Path, name: str, requested: list[Task] | None = None):
    root = root.resolve()
    study = get_study(root, name)
    allowed = resolve_tasks(study.tasks)
    if requested is not None and (not requested or not set(requested) <= set(allowed)):
        raise ValueError(f"Choose a nonempty subset of the registered tasks {allowed}")
    steps = study_steps(study, requested or study.tasks)
    from .references import resolved_overrides

    overrides = resolved_overrides(root, study, steps)
    if overrides:
        study = study.model_copy(update=overrides)
    required = set(requirements(study, steps, TASKS))
    if set(steps) - {"scdrs", "single_cell", "clawbio", "spatial_plot", "gene_set_enrichment"}:
        required.add("build")
    if "plink" in steps and not study.dosage:
        required.discard("dosage")
    if "sbayesr" in steps and "sbayes" not in steps and not study.ldm and study.bfile:
        required.remove("ldm")
        required.add("bfile")
    errors = [f"Missing field {key}" for key in sorted(required) if not getattr(study, key)]
    for step, package in [("tensorqtl", "tensorqtl"), ("single_cell", "scanpy"), ("human_align", "Bio")]:
        if step in steps and not find_spec(package):
            errors.append(f"Missing Python package {package}")
    if ("spatial_plot" in steps and study.spatial_coords and study.spatial_coords.lower().endswith(".h5ad")
            and not find_spec("anndata")):
        errors.append("Install HGA spatial extra for H5AD coordinates, or supply CSV/TSV.")
    if "single_cell" in steps and study.cell_type_key and not study.donor_key:
        errors.append("A cell type key requires a donor key")
    if "coloc" in steps and study.outcome_type == "quant" and not study.outcome_sd:
        errors.append("Provide outcome_sd on the GWAS phenotype scale")
    if "rvtests" in steps:
        if study.rvtests_test == "exactCMC" and (study.outcome_type != "cc" or study.covariates):
            errors.append("exactCMC requires cc and no covariates")
        if study.rvtests_vcf and not study.rvtests_vcf.endswith(".vcf.gz"):
            errors.append("RVTESTS requires a bgzip .vcf.gz with adjacent .tbi")
    if "burden" in steps and study.burden_model == "fisher" and study.covariates:
        errors.append("Fisher burden is unadjusted. Covariates cannot be used.")
    if "cis_qtl" in steps and study.build != study.qtl_build:
        errors.append("GWAS and QTL genome builds differ. Harmonize coordinates first.")
    if {"ldsc", "smr", "cojo", "sbayesr"}.intersection(steps) and (
        study.build != study.ld_build or study.ancestry != study.ld_ancestry
    ):
        errors.append("Declared LD build or population differs from GWAS.")
    if "sbayesr" in steps:
        if study.burn_in >= study.chain_length:
            errors.append("burn_in must be smaller than chain_length")
        if study.ldm and not study.ldm.endswith((".full", ".band", ".shrunk", ".sparse")):
            errors.append("Use an LD prefix ending in .full, .band, .shrunk or .sparse")
    if "clawbio" in steps and not study.allow_public_lookup:
        errors.append(
            "ClawBio sends the selected rsID to external databases. Set allow_public_lookup locally."
        )
    paths = {}
    for key in sorted(required & FILES):
        value = getattr(study, key)
        if not value:
            continue
        for suffix in SUFFIXES.get(key, [""]):
            path = (root / (value + suffix)).resolve()
            if (
                not path.is_relative_to(root)
                or not path.is_file()
                or not path.stat().st_size
                or (suffix and path != Path(str((root / value).resolve()) + suffix))
            ):
                errors.append(f"Missing, empty or out-of-workspace file for {key}{suffix}")
            else:
                paths[key + suffix] = path
    binaries = {}
    for tool in sorted({TOOLS[s] for s in steps if s in TOOLS}):
        found = executable(tool)
        if found:
            binaries[tool] = str(Path(found).absolute())
        else:
            errors.append(f"Missing tool {tool}")
    extra_checks(study, steps, binaries, paths, errors)
    for module in EXTENSIONS:
        if module.TASKS.keys() & set(steps):
            module.check(root, study, steps, paths, binaries, errors)
    public = {
        "study": name,
        "synthetic": study.synthetic,
        "steps": steps,
        "blockers": errors,
        "network_lookup": "clawbio" in steps or ("upstream" in steps and any(
            step.tool == "clawbio" for step in study.native_steps)),
        "ready": not errors,
    }
    if set(steps) & {"meta_ivw", "meta_random", "metal", "plink_meta", "gwama", "metasoft"}:
        public["meta_settings"] = {"cohorts": len(study.meta_studies), "scheme": study.meta_scheme,
                                   "overlap": study.meta_overlap, "outcome_type": study.outcome_type}
    if "meta_random" in steps:
        public["meta_tau"] = study.meta_tau
    if "upstream" in steps:
        public["upstream_tools"] = [step.tool for step in study.native_steps]
    if "gwas" in steps and study.summary_from:
        public["summary_from"] = study.summary_from
    if set(steps) & {"bayes", "sbayes"}:
        public["gctb_model"] = study.gctb_model
    if "cojo" in steps:
        public["cojo_settings"] = {"mode": study.cojo_mode, "collinear": study.cojo_collinear}
        if study.cojo_mode == "select":
            public["cojo_settings"]["p"] = study.cojo_p
    if "rvtests" in steps:
        public["rvtests_settings"] = {
            "test": study.rvtests_test, "max_maf": study.rvtests_max_maf,
            "outcome_type": study.outcome_type, "covariates": bool(study.covariates),
        }
    if "burden" in steps:
        public["burden_settings"] = {
            "model": study.burden_model, "max_eaf": study.burden_max_eaf,
            "min_variants": study.burden_min_variants, "covariates": bool(study.covariates),
        }
    return public, study, paths, binaries
