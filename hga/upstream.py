"""Full upstream entry points. Only the local operator supplies programs and arguments."""

import os
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Annotated

from pydantic import BaseModel, ConfigDict, Field, model_validator

# An index for discovery, never an option allowlist. Each installed program parses its own argv.
INDEX = {
    "gcta": "GRM, sparse GRM, PCA, GREML, bivariate GREML, LDMS, HE regression, prediction, "
            "G×E, MLMA/LOCO, fastGWA/GLMM, COJO, mtCOJO, GSMR, fastBAT, mBAT-combo, "
            "ACAT-V, LD, simulation",
    "gctb": "Bayes B/C/S/N/NS/R, SBayes C/S/R/RC, MCMC, annotations, full/shrunk/sparse "
            "and block LD, eigen decomposition, summary imputation, prediction, GWFM and credible sets",
    "osca": "BOD conversion, QC, ORM, OREML, MOA, MOMENT, omics association and prediction",
    "plink": "PLINK 1.9 data management, QC, LD, IBD, association, meta-analysis and scoring",
    "plink2": "PLINK 2 import/export, QC, PCA, KING, GLM, clumping and scoring",
    "regenie": "Whole-genome regression, single variants, masks, burden and kernel tests",
    "saige-null": "SAIGE step 1 null model and variance ratios",
    "saige-test": "SAIGE step 2 association and SAIGE-GENE+",
    "saige-grm": "SAIGE sparse GRM construction",
    "rvtests": "RVTESTS single-variant and region-based tests",
    "vep": "Ensembl VEP annotation, plugins and output formats",
    "metal": "METAL command scripts, heterogeneity, overlap and genomic control",
    "metasoft": "METASOFT fixed, conventional random and Han–Eskin RE2 tests",
    "mrmega": "MR-MEGA cross-ancestry meta-regression",
    "gwama": "GWAMA fixed/random effects and heterogeneity",
    "ldsc": "LD scores, heritability, partitioning and genetic correlation",
    "munge": "LDSC munge_sumstats.py",
    "ldsc-annot": "LDSC make_annot.py",
    "prsice": "PRSice-2 command-line binary, clumping, thresholding and scoring",
    "prsice-r": "PRSice.R driver, including regression and plots",
    "prscs": "PRS-CS continuous shrinkage",
    "prscsx": "PRS-CSx cross-population models",
    "fusion": "FUSION association and permutation",
    "fusion-weights": "FUSION prediction model training",
    "fusion-post": "FUSION post-processing, joint and conditional tests",
    "spredixcan": "MetaXcan S-PrediXcan",
    "smultixcan": "MetaXcan S-MultiXcan",
    "predixcan": "MetaXcan PrediXcan",
    "multixcan": "MetaXcan MultiXcan",
    "magma": "SNP annotation, gene, gene-set, gene-property, joint and interaction models",
    "scdrs": "munge-gs, compute-score and perform-downstream",
    "smr": "BESD management, SMR, HEIDI, multiple instruments and plot data",
    "tensorqtl": "tensorQTL module CLI including permutation, interaction and trans analyses",
    "gsmap": "gsMap spatial analysis and plotting",
    "gwaslab-agent": "GWASLab Agent CLI",
    "clawbio": "ClawBio CLI, including remote queries",
    "coloc": "Operator R driver for the coloc package, including SuSiE workflows",
    "scanpy": "Operator Python driver for Scanpy",
}
PROGRAMS = {"gcta": "gcta64", "gwama": "GWAMA", "mrmega": "MR-MEGA", "prsice": "PRSice_linux", "rvtests": "rvtest"}
R_SCRIPTS = {
    "fusion": "HGA_FUSION_SCRIPT", "fusion-weights": "HGA_FUSION_WEIGHTS_SCRIPT",
    "fusion-post": "HGA_FUSION_POST_SCRIPT", "coloc": "HGA_COLOC_SCRIPT",
    "saige-null": "HGA_SAIGE_STEP1", "saige-test": "HGA_SAIGE_STEP2",
    "saige-grm": "HGA_SAIGE_GRM", "prsice-r": "HGA_PRSICE_SCRIPT",
}
PY_SCRIPTS = {
    "prscs": ("HGA_PRSCS_PYTHON", "HGA_PRSCS"),
    "prscsx": ("HGA_PRSCSX_PYTHON", "HGA_PRSCSX"),
    "scanpy": ("HGA_SCANPY_PYTHON", "HGA_SCANPY_SCRIPT"),
    "munge": ("HGA_LDSC_PYTHON", "HGA_MUNGE_SCRIPT"),
    "ldsc-annot": ("HGA_LDSC_PYTHON", "HGA_LDSC_ANNOT_SCRIPT"),
    **{k: ("HGA_METAXCAN_PYTHON", f"HGA_{k.upper()}_SCRIPT")
       for k in ("spredixcan", "smultixcan", "predixcan", "multixcan")},
}
MODULES = {"tensorqtl": "tensorqtl", "gsmap": "gsMap.main"}


def prefix(tool, locate, root=None):
    """Resolve the same command for local direct calls and registered jobs."""
    if tool not in INDEX:
        raise ValueError("Unknown upstream tool")

    def program(name):
        found = locate(name)
        if not found:
            raise ValueError(f"Missing tool {name}")
        return found

    def script(key):
        path = Path(os.getenv(key, ""))
        if not path.is_file():
            raise ValueError(f"Set {key} to a trusted script")
        return str(path.resolve())

    def python(key):
        path = shutil.which(os.getenv(key, sys.executable))
        if not path:
            raise ValueError(f"Invalid {key}")
        # Preserve the interpreter path of the selected virtual environment.
        return str(Path(path).absolute())

    if tool == "metasoft":
        return [program("java"), "-jar", script("HGA_METASOFT_JAR")]
    if tool in R_SCRIPTS:
        return [program("Rscript"), "--vanilla", script(R_SCRIPTS[tool])]
    if tool in PY_SCRIPTS:
        interpreter, key = PY_SCRIPTS[tool]
        return [python(interpreter), script(key)]
    if tool in MODULES:
        key = f"HGA_{tool.upper()}_PYTHON"
        runner = python(key)
        if tool == "gsmap" and root is not None and not os.getenv(key):
            from .gsmap import _paths
            local = _paths(root)[1]
            if local.is_file():
                runner = str(local)
        module = MODULES[tool]
        probe = "import importlib.util,sys; sys.exit(importlib.util.find_spec(sys.argv[1]) is None)"
        try:
            result = subprocess.run([runner, "-I", "-c", probe, module.split(".")[0]],
                                    stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                                    stderr=subprocess.DEVNULL, timeout=15)
        except (OSError, subprocess.TimeoutExpired) as exc:
            raise ValueError(f"Check {key}") from exc
        if result.returncode:
            raise ValueError(f"Install {module} in the environment selected by {key}")
        return [runner, "-I", "-m", module]
    if tool in {"ldsc", "scdrs"} and os.getenv(f"HGA_{tool.upper()}_PYTHON"):
        return [python(f"HGA_{tool.upper()}_PYTHON"), script(f"HGA_{tool.upper()}")]
    binary = program(PROGRAMS.get(tool, tool))
    if tool == "gwaslab-agent" and Path(binary).resolve() == Path(sys.executable).resolve():
        return [binary, "-m", "gwaslab_agent"]
    return [binary]


def describe(tool):
    if tool == "metasoft":
        env = ["HGA_JAVA", "HGA_METASOFT_JAR"]
    elif tool in R_SCRIPTS:
        env = ["HGA_RSCRIPT", R_SCRIPTS[tool]]
    elif tool in PY_SCRIPTS:
        env = list(PY_SCRIPTS[tool])
    elif tool in MODULES:
        env = [f"HGA_{tool.upper()}_PYTHON"]
    else:
        env = ["HGA_" + PROGRAMS.get(tool, tool).upper().replace("-", "_")]
        if tool in {"ldsc", "scdrs"}:
            env.append(env[0] + "_PYTHON")
    return {"capabilities": INDEX[tool], "environment": env}


Name = Annotated[str, Field(pattern=r"^[A-Za-z][A-Za-z0-9_]*$")]
TOKEN = re.compile(r"\{([A-Za-z][A-Za-z0-9_]*)\}")


class NativeInput(BaseModel):
    model_config = ConfigDict(extra="forbid")
    path: str = Field(min_length=1)
    suffixes: list[Annotated[str, Field(pattern=r"^(?:\.[A-Za-z0-9_.-]+)?$")]] = Field(
        default_factory=lambda: [""], min_length=1
    )
    members: list[str] = Field(default_factory=list)

    @model_validator(mode="after")
    def validate_members(self):
        if self.members and self.suffixes != [""]:
            raise ValueError("Use directory members or prefix suffixes separately")
        for name in self.members:
            if (not name or Path(name).anchor or ".." in Path(name).parts
                    or "\\" in name or name.startswith("/")):
                raise ValueError("Expected a relative directory member")
        return self

    def parts(self):
        if self.members:
            return ["/" + name for name in self.members]
        return self.suffixes


class NativeStep(BaseModel):
    model_config = ConfigDict(extra="forbid")
    tool: str
    args: list[str] = Field(min_length=1)
    outputs: list[str] = Field(min_length=1)

    @model_validator(mode="after")
    def validate_step(self):
        if self.tool not in INDEX:
            raise ValueError("Unknown native tool. See hga tools")
        for item in self.outputs:
            if (not re.fullmatch(r"[A-Za-z0-9_.-]+(?:/[A-Za-z0-9_.-]+)*", item)
                    or re.fullmatch(r"hga-step-\d+\.log", item, re.I)
                    or set(item.split("/")) & {".", ".."}):
                raise ValueError("Expected run-relative output filenames")
        for value in self.args:
            # Local studies are trusted job definitions, never a remote argv API.
            if ("\0" in value or re.search(r"(^|[=,])(?:[A-Za-z]:|[/\\])|(?:^|[/\\=,])\.\.(?:[/\\]|$)", value)):
                raise ValueError("Use input placeholders and run-relative outputs")
        return self


class Fields(BaseModel):
    native_inputs: dict[Name, NativeInput] = Field(default_factory=dict)
    native_steps: list[NativeStep] = Field(default_factory=list)


TASKS = {"upstream": ("Run a locally registered upstream workflow and check declared files", [],
                      ["native_steps"])}
TOOLS = {}
RESOURCES = {}
SUFFIXES = {}
INTENTS = {"upstream": r"\bupstream\b|原生命令|原生流程"}


def check(root, study, steps, paths, binaries, errors):
    from .plan import executable

    if "upstream" not in steps:
        return
    if set(steps) != {"upstream"}:
        errors.append("Register upstream as a separate study from structured analyses")
    if any(s.tool == "clawbio" for s in study.native_steps) and not study.allow_public_lookup:
        errors.append("ClawBio requires explicit public lookup permission")
    for key, item in study.native_inputs.items():
        base = (root / item.path).resolve()
        for suffix in item.parts():
            path = (root / (item.path + suffix)).resolve()
            if (Path(item.path).anchor or not base.is_relative_to(root)
                    or not path.is_relative_to(root) or path != Path(str(base) + suffix)
                    or not path.is_file() or not path.stat().st_size):
                errors.append(f"Invalid native input {key}{suffix}")
            else:
                paths[f"native.{key}{suffix}"] = path
    seen = set()
    for i, step in enumerate(study.native_steps):
        if seen.intersection(step.outputs) or len(set(step.outputs)) != len(step.outputs):
            errors.append("Native steps must declare distinct outputs")
        seen.update(step.outputs)
        for arg in step.args:
            if set(TOKEN.findall(arg)) - study.native_inputs.keys():
                errors.append(f"Unknown input placeholder in step {i + 1}")
        try:
            args = prefix(step.tool, executable, root)
        except ValueError as exc:
            errors.append(str(exc))
            continue
        for j, part in enumerate(args):
            if j == 0 or (part not in {"--vanilla", "-m", "-I", "-jar"} and args[j - 1] != "-m"):
                binaries[f"native.{step.tool}.{j}"] = str(Path(part).absolute())


def run(task, paths, study, binaries, out, commands):
    from .backends import execute
    from .plan import executable

    root = out.parent.parent
    work = out / "upstream"
    work.mkdir()
    names = {}
    for key, item in study.native_inputs.items():
        suffix = item.parts()[0]
        val = str(paths[f"native.{key}{suffix}"])
        names[key] = val.removesuffix(suffix.replace("/", os.sep))
    for i, step in enumerate(study.native_steps, 1):
        launch = prefix(step.tool, executable, root)
        for j, part in enumerate(launch):
            key = f"native.{step.tool}.{j}"
            if key in binaries:
                if binaries[key] != str(Path(part).absolute()):
                    raise ValueError("Native program changed after planning")
                launch[j] = binaries[key]
        args = [TOKEN.sub(lambda m: names[m[1]], arg) for arg in step.args]
        for name in step.outputs:
            if (work / name).exists():
                raise ValueError("Output already exists before native step")
        try:
            execute([*launch, *args], work, f"hga-step-{i}", commands, tool=step.tool)
        finally:
            if commands and commands[-1]["log"] == f"hga-step-{i}.log":
                commands[-1]["log"] = "upstream/" + commands[-1]["log"]
        for name in step.outputs:
            target = work / name
            if target.resolve() != target or not target.is_file() or not target.stat().st_size:
                raise RuntimeError(f"Missing or invalid declared output at native step {i}")
    for step in study.native_steps:
        for name in step.outputs:
            path = work / name
            if path.resolve() != path or not path.is_file() or not path.stat().st_size:
                raise RuntimeError("Declared native output removed or redirected by a later step")
    return {"commands": len(study.native_steps),
            "declared_files": sum(len(s.outputs) for s in study.native_steps),
            "validation": "exit status and declared nonempty files only"}
