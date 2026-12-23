"""METASOFT 2.0.1 fixed, conventional random and Han–Eskin RE2 tests."""

import os
from pathlib import Path

import numpy as np
import pandas as pd
from pydantic import BaseModel

from . import meta


class Fields(BaseModel):
    metasoft_table: str | None = None


TASKS = {
    "metasoft": ("METASOFT fixed, random and Han–Eskin RE2 association tests", [],
                 ["meta_studies", "meta_overlap", "outcome_type", "metasoft_table"]),
}
TOOLS = {"metasoft": "java"}
RESOURCES = {"metasoft_table": "HanEskinPvalueTable.txt from the METASOFT 2.0.1 distribution"}
SUFFIXES = {}
INTENTS = {"metasoft": r"(?<![a-z])metasoft(?![a-z])|han[ –-]?eskin|\bre2\b"}


def check(root, study, steps, paths, binaries, errors):
    if "metasoft" not in steps:
        return
    if not set(steps).intersection({*meta.TASKS, "gwama"}):
        meta.check(root, study, ["meta_ivw"], paths, binaries, errors)
    if study.meta_overlap != "independent" or study.meta_scheme != "stderr":
        errors.append("METASOFT requires independent cohorts and meta_scheme=stderr")
    if study.meta_tau != "dl":
        errors.append("METASOFT conventional random effects use meta_tau=dl")
    jar = Path(os.getenv("HGA_METASOFT_JAR", ""))
    if not jar.is_file() or not jar.stat().st_size:
        errors.append("Set HGA_METASOFT_JAR to the installed Metasoft.jar")
    else:
        binaries["metasoft_jar"] = str(jar.resolve())
    if "metasoft_table" in paths:
        try:
            # The Java loader skips one header and one label per row, then reads
            # 331 thresholds for each study count 2 through 50.
            with paths["metasoft_table"].open(encoding="ascii") as handle:
                next(handle, None)
                for count in range(2, 51):
                    fields = handle.readline().split()
                    if len(fields) != 332 or fields[0] != str(count):
                        raise ValueError
                    row = np.asarray(fields[1:], dtype=float)
                    if not np.all((0 <= row) & (row <= 1)):
                        raise ValueError
        except (ValueError, OSError):
            errors.append("Invalid METASOFT HanEskinPvalueTable.txt")


def _read(path, pool):
    # In v2 the last two header labels each describe K data columns. Parse only
    # the 16 scalar fields to avoid treating extra cohort data as a row index.
    with path.open(encoding="ascii") as stream:
        names = stream.readline().split()[:16]
    names = ["NUM_STUDY" if x == "#STUDY" else x for x in names]
    expected = ["RSID", "NUM_STUDY", "PVALUE_FE", "BETA_FE", "STD_FE", "PVALUE_RE", "BETA_RE",
                "STD_RE", "PVALUE_RE2", "STAT1_RE2", "STAT2_RE2", "PVALUE_BE", "I_SQUARE",
                "Q", "PVALUE_Q", "TAU_SQUARE"]
    if names != expected:
        raise ValueError("Unexpected METASOFT 2 output header")
    frame = pd.read_csv(path, sep=r"\s+", header=None, skiprows=1, usecols=range(16),
                        dtype=str, keep_default_na=False)
    frame.columns = names
    frame = frame.set_index("RSID", verify_integrity=True).drop(columns="PVALUE_BE").astype(float)
    if len(frame) != len(pool) or not frame.index.isin(pool.index).all():
        raise ValueError("Incomplete or unexpected METASOFT markers")
    frame = frame.loc[pool.index]
    p = frame[["PVALUE_FE", "PVALUE_RE", "PVALUE_RE2", "PVALUE_Q"]]
    if (not np.isfinite(frame.to_numpy()).all() or (p < 0).any().any() or (p > 1).any().any()
            or (frame[["STD_FE", "STD_RE"]] <= 0).any().any()
            or (frame[["Q", "TAU_SQUARE"]] < 0).any().any()
            or not frame.I_SQUARE.between(0, 100).all()
            or not (frame.NUM_STUDY == pool.K).all()):
        raise ValueError("Invalid METASOFT estimates, probabilities or study counts")
    # The native program prints six significant digits.
    for field, reference in (("BETA_FE", pool.BETA), ("STD_FE", pool.SE), ("Q", pool.Q)):
        if not np.allclose(frame[field], reference, rtol=1e-5, atol=1e-10):
            raise ValueError(f"METASOFT {field} disagrees with the inverse-variance cross-check")
    return frame


def run(task, paths, study, binaries, out, commands):
    from .backends import execute

    estimates = []
    pool, _, metrics = meta._prepare(task, paths, study, out, estimates)
    pool = pool.loc[pool.K >= 2]
    batch = max(1, 500_000 // len(estimates))
    with (out / "metasoft.input").open("w", encoding="ascii", newline="") as stream:
        for offset in range(0, len(pool), batch):
            ids = pool.index[offset:offset + batch]
            block = pd.concat([frame.reindex(ids) for frame in estimates], axis=1)
            block.to_csv(stream, sep="\t", header=False, na_rep="NA")
    execute([binaries["java"], "-Duser.language=en", "-Duser.country=US", "-jar",
             binaries["metasoft_jar"], "-input", "metasoft.input",
             "-pvalue_table", str(paths["metasoft_table"]), "-output", "metasoft.out",
             "-log", "metasoft.log"], out, "metasoft_console", commands)
    result = _read(out / "metasoft.out", pool)
    data = pool[["CHR", "POS", "EA", "NEA", "N", "EAF"]].join(result, validate="one_to_one")
    data.to_csv(out / "metasoft.tsv", sep="\t", index_label="SNP")
    return {**metrics, "min_p_fe": float(result.PVALUE_FE.min()),
            "min_p_re": float(result.PVALUE_RE.min()), "min_p_re2": float(result.PVALUE_RE2.min()),
            "heterogeneity_p_lt_05": int((result.PVALUE_Q < 0.05).sum())}
