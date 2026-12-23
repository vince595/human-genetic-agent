"""GCTA fastGWA for a complete cohort with a supplied sparse GRM."""

import numpy as np
import pandas as pd
from pydantic import BaseModel


class Fields(BaseModel):
    fastgwa_grm: str | None = None


TASKS = {"fastgwa": ("GCTA fastGWA-MLM or fastGWA-GLMM with a sparse GRM", [],
                     ["bfile", "pheno", "outcome_type", "fastgwa_grm"])}
TOOLS = {"fastgwa": "gcta64"}
RESOURCES = {"fastgwa_grm": "GCTA sparse GRM prefix, .grm.id and zero-based .grm.sp"}
SUFFIXES = {"fastgwa_grm": [".grm.id", ".grm.sp"]}
INTENTS = {"fastgwa": r"fast[ _-]?gwa(?!s)"}


def check(root, study, steps, paths, binaries, errors):
    if "fastgwa" in steps and study.qcovar and "qcovar" not in paths:
        errors.append("Missing fastGWA quantitative covariates")


def _inputs(paths, binary):
    from .backends import check_plink

    check_plink(paths, "grm", None)

    def read(key):
        return pd.read_csv(paths[key], sep=r"\s+", header=None, dtype=str, keep_default_na=False)

    pheno = read("pheno")
    n = len(pheno)
    y = pheno[2].astype(float)
    if y.nunique() <= 1 or (binary and set(y) != {0, 1}):
        raise ValueError("Require a varying phenotype and 0/1 control/case coding for fastGWA-GLMM")
    if "qcovar" in paths:
        cov = read("qcovar").iloc[:, 2:].to_numpy(float)
        x = np.column_stack((np.ones(n), cov))
        if n <= x.shape[1] + 1 or np.linalg.matrix_rank(x) != x.shape[1]:
            raise ValueError("Collinear covariates or insufficient fastGWA degrees of freedom")
    ids = read("fastgwa_grm.grm.id")
    if (ids.shape != (n, 2) or ids.duplicated().any()
            or len(ids.merge(pheno[[0, 1]], on=[0, 1])) != n):
        raise ValueError("Sparse GRM IDs must uniquely match phenotype and PLINK FID/IID")
    pairs = set()
    diagonal = 0
    with paths["fastgwa_grm.grm.sp"].open(encoding="utf8") as stream:
        for line in stream:
            left, right, value = line.split()
            i, j, v = int(left), int(right), float(value)
            if not (0 <= i < n and 0 <= j < n and np.isfinite(v)):
                raise ValueError("Invalid sparse GRM index or value")
            key = max(i, j) * n + min(i, j)
            if key in pairs or (i == j and v <= 0):
                raise ValueError("Duplicate sparse GRM pair or nonpositive diagonal")
            pairs.add(key)
            diagonal += i == j
    if diagonal != n:
        raise ValueError("Sparse GRM requires one diagonal per sample")
    return n


def run(task, paths, study, binaries, out, commands):
    from .backends import execute

    binary = study.outcome_type == "cc"
    n = _inputs(paths, binary)
    args = [
        binaries["gcta64"], "--bfile", str(paths["bfile.bed"].with_suffix("")),
        "--grm-sparse", str(paths["fastgwa_grm.grm.sp"]).removesuffix(".grm.sp"),
        "--pheno", str(paths["pheno"]),
        "--fastGWA-mlm-binary" if binary else "--fastGWA-mlm",
        "--thread-num", str(study.threads), "--out", "association",
    ]
    if "qcovar" in paths:
        args.extend(["--qcovar", str(paths["qcovar"])])
    execute(args, out, "fastgwa", commands)
    log = (out / "fastgwa.log").read_text(errors="replace").lower()
    table = pd.read_csv(out / "association.fastGWA", sep=r"\s+", dtype=str, keep_default_na=False)
    if (table.empty or table.SNP.duplicated().any() or table.SNP.isin(["", "."]).any()
            or (table.A1 == table.A2).any()):
        raise ValueError("Invalid or duplicate fastGWA markers")
    if binary:
        column = "CONVERGE" if "CONVERGE" in table else "CON"
        if not table[column].isin(["0", "1"]).all():
            raise ValueError("Invalid fastGWA convergence indicator")
        usable = table.loc[table[column] == "1"].copy()
    else:
        usable = table.copy()
    cols = ["N", "AF1", "BETA", "SE", "P"]
    num = usable[cols].astype(float)
    if (usable.empty or not np.isfinite(num).all().all() or not num.N.between(3, n).all()
            or (num.N % 1 != 0).any() or not num.AF1.between(0, 1, inclusive="neither").all()
            or not num.P.between(0, 1).all() or (num.SE <= 0).any()):
        raise ValueError("No estimable tests or invalid fastGWA statistics")
    usable.rename(columns={"A1": "EA", "A2": "NEA", "AF1": "EAF"}).to_csv(
        out / "fastgwa.tsv", sep="\t", index=False
    )
    return {"requested_model": "GLMM" if binary else "MLM", "samples": n,
            "linear_regression_reported": "linear regression" in log,
            "tested": len(usable), "nonconverged": len(table) - len(usable),
            "min_p": float(num.P.min()), "p_underflow": int((num.P == 0).sum())}
