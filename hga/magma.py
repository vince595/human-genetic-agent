"""MAGMA summary-level association and regression on gene annotations."""

import re
from typing import Literal

import numpy as np
import pandas as pd
from pydantic import BaseModel, Field
from scipy.stats import false_discovery_control


class Fields(BaseModel):
    magma_gene_loc: str | None = None
    magma_sets: str | None = None
    magma_covar: str | None = None
    magma_window_kb: int = Field(default=0, ge=0, le=10000)
    magma_direction: Literal["both", "pos", "neg"] = "both"
    magma_condition: str | None = Field(default=None, pattern=r"^[A-Za-z][A-Za-z0-9_.]{0,79}$")


TASKS = {
    "magma": ("MAGMA SNP-to-gene annotation and SNP-wise mean tests", ["gwas"],
              ["bfile", "ancestry", "ld_ancestry", "ld_build", "magma_gene_loc"]),
    "magma_sets": ("MAGMA competitive gene-set tests", ["magma"], ["magma_sets"]),
    "magma_property": ("MAGMA gene-property regression", ["magma"], ["magma_covar"]),
}
TOOLS = dict.fromkeys(TASKS, "magma")
RESOURCES = {
    "magma_gene_loc": "Headerless MAGMA gene locations in the study genome build",
    "magma_sets": "MAGMA sets in row format with gene identifiers matching the location file",
    "magma_covar": "Headered MAGMA gene ID and continuous property columns",
}
SUFFIXES = {}
INTENTS = {
    "magma": r"m[ae]gma",
    "magma_sets": r"m[ae]gma.{0,30}(?:(?<![a-z])sets?(?![a-z])|pathway|基因集|通路)",
    "magma_property": r"m[ae]gma.{0,30}(?:propert(?:y|ies)|covar|基因属性|基因特性)",
}


def _read_text(path):
    with path.open(encoding="utf8") as handle:
        for line in handle:
            if line.strip() and not line.lstrip().startswith("#"):
                yield line.split()


def _validate_index(path, locations):
    seen = set()
    for row in _read_text(path):
        if row[0] in seen:
            raise ValueError("Duplicate MAGMA gene or set identifier")
        seen.add(row[0])
        if locations:
            if (len(row) < 4 or not re.fullmatch(r"[1-9]|1\d|2[0-4]|X|Y", row[1])
                    or not 0 < int(row[2]) <= int(row[3])):
                raise ValueError("Expected headerless gene ID, chromosome, start and stop")
        elif len(row) < 2 or len(row[1:]) != len(set(row[1:])):
            raise ValueError("Expected one MAGMA set name and unique gene IDs per line")
    if not seen:
        raise ValueError("Missing MAGMA annotations")


def check(root, study, steps, paths, binaries, errors):
    if "magma" not in steps:
        return
    if study.build != study.ld_build or study.ancestry != study.ld_ancestry:
        errors.append("MAGMA requires matching GWAS and LD reference build and ancestry")
    try:
        for field in ("magma_gene_loc", "magma_sets"):
            if field in paths:
                _validate_index(paths[field], field == "magma_gene_loc")
        if "magma_covar" in paths:
            path = paths["magma_covar"]
            header = next(_read_text(path), [])
            cov = pd.read_csv(path, sep=r"\s+", dtype=str, keep_default_na=False)
            if (len(header) < 2 or len(set(header)) != len(header) or cov.empty
                    or list(cov) != header or cov.iloc[:, 0].duplicated().any()
                    or not np.isfinite(cov.iloc[:, 1:].to_numpy(float)).all()):
                raise ValueError("Use unique gene IDs and complete numeric MAGMA covariates")
            if study.magma_condition and (
                study.magma_condition not in header[1:] or len(header) < 3
            ):
                raise ValueError("Supply magma_condition and at least one other property column")
    except (ValueError, OSError) as exc:
        errors.append(f"Check MAGMA annotations. {exc}")


def _results(out, task):
    gene = task == "magma"
    path = out / (task + (".genes.out" if gene else ".gsa.out"))
    frame = pd.read_csv(path, sep=r"\s+", comment="#", dtype=str, keep_default_na=False)
    key = "GENE" if gene else "VARIABLE"
    columns = ["P", "ZSTAT"] if gene else ["P", "BETA", "SE", "NGENES"]
    if (frame.empty or not {key, *columns} <= set(frame) or frame[key].duplicated().any()
            or frame[key].isin(["", "NA"]).any()
            or not np.isfinite(frame[columns].to_numpy(float)).all()
            or not frame.P.astype(float).between(0, 1).all()):
        raise ValueError(f"Invalid or empty {task} results")
    if not gene:
        expected = "SET" if task == "magma_sets" else "COVAR"
        if ("TYPE" not in frame or not frame.TYPE.eq(expected).all()
                or not (frame[["SE", "NGENES"]].to_numpy(float) > 0).all()):
            raise ValueError(f"Invalid {task} regression output")
    p = frame.P.to_numpy(float)
    frame["Q_BH"] = false_discovery_control(p)
    frame.to_csv(out / (task + ".tsv"), sep="\t", index=False)
    return {"tested": len(frame), "min_p": float(p.min()), "bh_lt_05": int((frame.Q_BH < 0.05).sum())}


def run(task, paths, study, binaries, out, commands):
    from .backends import check_plink, execute

    tool = binaries["magma"]
    metrics = {}
    if task == "magma":
        stats = pd.read_csv(out / "gwas.tsv", sep="\t", dtype={"SNP": str}, keep_default_na=False)
        if (stats.N % 1 != 0).any() or stats.SNP.str.startswith("#").any():
            raise ValueError("MAGMA requires integer per-SNP sample counts and valid SNP IDs")
        metrics = check_plink(paths, "magma", stats)
        stats[["SNP", "P", "N"]].astype({"N": "int64"}).to_csv(
            out / "magma.pval", sep="\t", index=False
        )
        annotate = [tool, "--annotate"]
        if study.magma_window_kb:
            annotate.append(f"window={study.magma_window_kb}")
        annotate += ["--snp-loc", str(paths["bfile.bim"]), "--gene-loc",
                     str(paths["magma_gene_loc"]), "--out", "annotation"]
        execute(annotate, out, "magma_annotate_process", commands)
        if not (out / "annotation.genes.annot").stat().st_size:
            raise ValueError("Empty MAGMA annotation")
        # Prevent MAGMA from silently loading an unregistered adjacent .synonyms file.
        args = [tool, "--bfile", str(paths["bfile.bed"].with_suffix("")), "synonyms=0",
                "--gene-annot", "annotation.genes.annot", "--pval", "magma.pval", "use=SNP,P",
                "ncol=N", "duplicate=error", "--gene-model", "snp-wise=mean"]
        metrics["window_kb"] = study.magma_window_kb
        metrics["n_below_50"] = int((stats.N < 50).sum())
    else:
        args = [tool, "--gene-results", "magma.genes.raw"]
        if task == "magma_sets":
            args.extend(["--set-annot", str(paths["magma_sets"])])
        elif task == "magma_property":
            args.extend(["--gene-covar", str(paths["magma_covar"]),
                         "--model", f"direction={study.magma_direction}"])
            if study.magma_condition:
                args.append(f"condition-hide={study.magma_condition}")
            metrics.update(direction=study.magma_direction, conditioning=study.magma_condition)
        else:
            raise ValueError("Unknown MAGMA analysis")
        args.extend(["--settings", "abbreviate=0"])
    execute([*args, "--out", task], out, task + "_process", commands)
    if not (out / "magma.genes.raw").stat().st_size:
        raise ValueError("Missing MAGMA gene statistics")
    return {**metrics, **_results(out, task)}
