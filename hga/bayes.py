"""Registered GCTB models for quantitative phenotypes and GWAS summaries."""

import math
from typing import Annotated, Literal

import numpy as np
import pandas as pd
from pydantic import BaseModel, Field


class Fields(BaseModel):
    gctb_model: (
        Literal[
            "BayesB",
            "BayesC",
            "BayesS",
            "BayesN",
            "BayesNS",
            "BayesR",
            "SBayesC",
            "SBayesS",
            "SBayesR",
        ]
        | None
    ) = None
    gctb_window_mb: float | None = Field(default=None, ge=0.000001, le=1000, allow_inf_nan=False)
    gctb_hsq: float | None = Field(default=None, gt=0, lt=1, allow_inf_nan=False)
    gctb_pi: list[Annotated[float, Field(gt=0, lt=1, allow_inf_nan=False)]] | None = Field(
        default=None, min_length=1, max_length=32
    )
    gctb_gamma: list[Annotated[float, Field(ge=0, allow_inf_nan=False)]] | None = Field(
        default=None, min_length=2, max_length=32
    )


TASKS = {
    "bayes": (
        "GCTB quantitative-trait BayesB/C/S/N/NS/R",
        [],
        ["gctb_model", "bfile", "pheno", "outcome_type"],
    ),
    "sbayes": (
        "GCTB SBayesC/S/R with a supplied LD matrix",
        ["gwas"],
        ["gctb_model", "ldm", "ld_build", "ancestry", "ld_ancestry"],
    ),
}
TOOLS = {"bayes": "gctb", "sbayes": "gctb"}
RESOURCES = {}
SUFFIXES = {}
INTENTS = {
    "bayes": r"(?<![a-z])bayes[ _-]?(?:ns|[bcsnr])(?![a-z])|--bayes(?![a-z])",
    "sbayes": r"sbayes[ _-]?[cs](?![a-z])|--sbayes(?![a-z]|[ _-]?r)",
}


def check(root, study, steps, paths, binaries, errors):
    selected = TASKS.keys() & set(steps)
    if not selected:
        return
    model = study.gctb_model or ""
    if "bayes" in selected and (not model.startswith("Bayes") or study.outcome_type != "quant"):
        errors.append("bayes requires an individual-level Bayes model and outcome_type quant")
    if "sbayes" in selected:
        if not model.startswith("SBayes"):
            errors.append("sbayes requires SBayesC, SBayesS or SBayesR")
        if study.ld_build != study.build or study.ld_ancestry != study.ancestry:
            errors.append("GCTB LD build and ancestry must match the GWAS")
        if study.ldm and not study.ldm.endswith((".full", ".band", ".shrunk", ".sparse")):
            errors.append("Use a GCTB LD prefix ending in .full, .band, .shrunk or .sparse")
    if study.burn_in >= study.chain_length:
        errors.append("burn_in must be smaller than chain_length")
    if study.gctb_window_mb is not None and model not in {"BayesN", "BayesNS"}:
        errors.append("gctb_window_mb applies to BayesN or BayesNS")
    pi = study.gctb_pi or []
    gamma = study.gctb_gamma or []
    if model.endswith("R"):
        if (pi or gamma) and (
            len(pi) != len(gamma)
            or not math.isclose(sum(pi), 1, abs_tol=1e-8)
            or not gamma
            or gamma[0] != 0
            or any(v <= 0 for v in gamma[1:])
        ):
            errors.append(
                "BayesR needs equal-length pi and gamma, pi summing to 1 and one leading zero in gamma"
            )
    elif gamma or len(pi) > 1:
        errors.append("Only BayesR and SBayesR take mixture vectors. Use one gctb_pi value")


def run(task, paths, study, binaries, out, commands):
    from .backends import check_plink, execute

    if task == "bayes":
        dimensions = check_plink(paths, "grm", None)
        args = [
            "--bayes",
            study.gctb_model.removeprefix("Bayes"),
            "--bfile",
            str(paths["bfile.bed"].with_suffix("")),
            "--pheno",
            str(paths["pheno"]),
        ]
        if "qcovar" in paths:
            args.extend(["--covar", str(paths["qcovar"])])
        if study.gctb_model in {"BayesN", "BayesNS"}:
            # GCTB 2.5.5 can exit successfully without fitting a nested model
            # if the documented 1 Mb default is left implicit.
            args.extend(["--wind", str(study.gctb_window_mb or 1.0)])
        metrics = {
            "training_samples": dimensions["reference_samples"],
            "input_variants": dimensions["reference_snps"],
        }
    else:
        args = [
            "--sbayes",
            study.gctb_model.removeprefix("SBayes"),
            "--gwas-summary",
            "gwas.ma",
            "--ldm",
            str(paths["ldm.bin"].with_suffix("")),
        ]
        metrics = {}
    if study.gctb_hsq is not None:
        args.extend(["--hsq", str(study.gctb_hsq)])
    for name in ("pi", "gamma"):
        values = getattr(study, "gctb_" + name)
        if values:
            args.extend(["--" + name, ",".join(map(str, values))])
    args.extend(
        [
            "--chain-length",
            str(study.chain_length),
            "--burn-in",
            str(study.burn_in),
            "--seed",
            str(study.seed),
            "--thread",
            str(study.threads),
            "--out",
            task,
        ]
    )
    execute([binaries["gctb"], *args], out, task + "_fit", commands)
    return {**metrics, **posterior_metrics(out, task, study, study.gctb_model)}


def posterior_metrics(out, task, study, model):
    """Reject incomplete or unstable fits even when the GCTB process returns zero."""
    if not (out / (task + ".parRes")).stat().st_size:
        raise ValueError("No GCTB posterior parameters")
    effects = pd.read_csv(
        out / (task + ".snpRes"),
        sep=r"\s+",
        dtype=str,
        keep_default_na=False,
        usecols=["Name", "A1", "A2", "A1Effect", "PIP"],
    )
    if (
        effects.empty
        or effects.Name.duplicated().any()
        or (effects.A1 == effects.A2).any()
        or not np.isfinite(effects.A1Effect.astype(float)).all()
        or not effects.PIP.astype(float).between(0, 1).all()
    ):
        raise ValueError("Invalid GCTB posterior table")
    return {
        "model": model,
        "output_rows": len(effects),
        "chain_length": study.chain_length,
        "burn_in": study.burn_in,
        "seed": study.seed,
    }
