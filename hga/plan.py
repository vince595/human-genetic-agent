"""Only registered study files select data and authorize analysis backends."""

import os
import re
import shutil
import sys
from importlib.util import find_spec
from pathlib import Path
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field

Build = Literal["GRCh37", "GRCh38"]
Task = Literal[
    "gwas",
    "cis_qtl",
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


class Study(BaseModel):
    model_config = ConfigDict(extra="forbid", strict=True, str_strip_whitespace=True)
    tasks: list[Task] = Field(min_length=1)
    build: Build | None = None
    summary: str | None = None
    dosage: str | None = None
    traits: str | None = None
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
    "plink": ("PLINK BED to effect allele dosages", [], ["bfile"]),
    "gwas": ("Summary QC, Manhattan/QQ and COJO-format export", [], ["summary"]),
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
        "GCTA conditional and joint selection",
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
}
TOOLS = {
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
SUFFIXES = {"ldm": [".info", ".bin"], "bfile": [".bed", ".bim", ".fam"]}
FILES = {"summary", "dosage", "traits", "covariates", "bfile", "pheno", "qcovar", "ldm", "h5ad",
         "spatial_results", "spatial_coords", "gene_list", "gene_background", "gmt", "annotated_json", "query_fasta", "reference_fasta", "input_vcf", "clinvar_vcf"}


def executable(name: str) -> str | None:
    override = os.getenv("HGA_" + name.upper().replace("-", "_"))
    if override:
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
    for task in reversed(TASKS):
        if task in selected:
            selected.update(TASKS[task][1])
    return [task for task in TASKS if task in selected]


def get_study(root: Path, name: str) -> Study:
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]{0,79}", name):
        raise ValueError("Invalid study ID")
    path = (root / "studies" / f"{name}.json").resolve()
    if not path.is_relative_to(root.resolve()) or not path.is_file():
        raise ValueError("Unknown study ID")
    return Study.model_validate_json(path.read_bytes())


def plan(root: Path, name: str, requested: list[Task] | None = None):
    root = root.resolve()
    study = get_study(root, name)
    allowed = resolve_tasks(study.tasks)
    if requested is not None and (not requested or not set(requested) <= set(allowed)):
        raise ValueError(f"Choose a nonempty subset of the registered tasks {allowed}")
    steps = resolve_tasks(requested or study.tasks)
    if "cis_qtl" in steps and not study.dosage and "plink" in allowed and "plink" not in steps:
        steps.insert(0, "plink")
    from .references import resolved_overrides

    overrides = resolved_overrides(root, study, steps)
    if overrides:
        study = study.model_copy(update=overrides)
    required = {key for step in steps for key in TASKS[step][2]}
    if set(steps) - {"single_cell", "clawbio", "spatial_plot", "gene_set_enrichment"}:
        required.add("build")
    if "plink" in steps and not study.dosage:
        required.discard("dosage")
    if "sbayesr" in steps and not study.ldm and study.bfile:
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
    if "cis_qtl" in steps and study.covariates:
        required.add("covariates")
    if "greml" in steps and study.qcovar:
        required.add("qcovar")
    if "cis_qtl" in steps and study.build != study.qtl_build:
        errors.append("GWAS and QTL genome builds differ. Harmonize coordinates first.")
    if {"smr", "cojo", "sbayesr"}.intersection(steps) and (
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
            binaries[tool] = str(Path(found).resolve())
        else:
            errors.append(f"Missing tool {tool}")
    public = {
        "study": name,
        "synthetic": study.synthetic,
        "steps": steps,
        "blockers": errors,
        "network_lookup": "clawbio" in steps,
        "ready": not errors,
    }
    return public, study, paths, binaries
