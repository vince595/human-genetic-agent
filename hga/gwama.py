"""GWAMA fixed and random effects on harmonized linear or log-odds estimates."""

import numpy as np
import pandas as pd
from pydantic import BaseModel
from scipy import stats

from . import meta


class Fields(BaseModel):
    """GWAMA shares the study-wide meta-analysis configuration."""


TASKS = {
    "gwama": ("GWAMA fixed and random effects with heterogeneity tests", [],
              ["meta_studies", "meta_overlap", "outcome_type"]),
}
TOOLS = {"gwama": "GWAMA"}
RESOURCES = {}
SUFFIXES = {}
INTENTS = {"gwama": r"(?<![a-z])gwama(?![a-z])"}


def check(root, study, steps, paths, binaries, errors):
    if "gwama" not in steps:
        return
    if not set(steps).intersection(meta.TASKS):
        meta.check(root, study, ["meta_ivw"], paths, binaries, errors)
    if study.meta_overlap != "independent" or study.meta_scheme != "stderr":
        errors.append("GWAMA requires independent cohorts and meta_scheme=stderr")
    if study.meta_tau != "dl":
        errors.append("GWAMA uses DerSimonian-Laird. Set meta_tau=dl")


def _write_inputs(pool, estimates, out):
    files = []
    for i, cohort in enumerate(estimates, 1):
        # The same beta/SE interface works directly on log odds ratios. Do not exponentiate
        # them into odds ratios or reconstruct standard errors from rounded confidence limits.
        aligned = pool[["EA", "NEA"]].join(cohort, how="inner", validate="one_to_one")
        if aligned.empty:
            raise ValueError(f"GWAMA cohort {i} has no shared markers")
        file = f"gwama_input_{i}.tsv"
        aligned.to_csv(out / file, sep="\t", index_label="MARKERNAME")
        files.append(file)
    (out / "gwama.in").write_text("\n".join(files) + "\n", encoding="ascii")


def _validate(path, expected, random):
    data = pd.read_csv(path, sep=r"\s+", dtype=str, keep_default_na=False)
    required = {
        "rs_number", "reference_allele", "other_allele", "beta", "se", "z", "p-value",
        "q_statistic", "q_p-value", "i2", "n_studies",
    }
    if not required <= set(data):
        raise ValueError(f"Missing GWAMA beta/SE output fields {sorted(required - set(data))}")
    data = data.set_index("rs_number", verify_integrity=True)
    if len(data) != len(expected) or not data.index.isin(expected.index).all():
        raise ValueError("Incomplete or unexpected GWAMA markers")
    data = data.loc[expected.index]
    if not ((data.reference_allele.str.upper() == expected.EA)
            & (data.other_allele.str.upper() == expected.NEA)
            & (data.n_studies.astype(int) == expected.K)).all():
        raise ValueError("GWAMA allele orientation or number of studies differs from input")
    values = data[["beta", "se", "z", "p-value", "q_statistic", "q_p-value", "i2"]].astype(float)
    if (not np.isfinite(values).all().all() or (values.se <= 0).any()
            or not values["p-value"].between(0, 1).all()
            or not values["q_p-value"].between(0, 1).all()
            or (values.q_statistic < -1e-6).any() or not values.i2.between(0, 100).all()):
        raise ValueError("Invalid GWAMA association or heterogeneity statistics")
    # GWAMA 2.2.2 prints rounded results. Check both the scale and the requested estimator.
    for column, reference in [("beta", expected.BETA), ("se", expected.SE)]:
        if not np.allclose(values[column], reference, atol=1e-6, rtol=1e-4):
            raise ValueError(f"GWAMA {column} disagrees with the independent numerical check")
    if not np.allclose(values.z.abs(), (expected.BETA / expected.SE).abs(), atol=1e-6, rtol=1e-5):
        raise ValueError("GWAMA Z disagrees with the independent numerical check")
    if not random and not np.allclose(values.q_statistic, expected.Q, atol=1e-5, rtol=1e-4):
        raise ValueError("GWAMA Cochran Q disagrees with the independent numerical check")
    return values


def run(task, paths, study, binaries, out, commands):
    from .backends import execute

    estimates = []
    pool, _, metrics = meta._prepare(task, paths, study, out, estimates)
    pool = pool.loc[pool.K >= 2].drop(columns="W").copy()
    _write_inputs(pool, estimates, out)
    df = pool.K - 1
    pool["P_HET"] = stats.chi2.sf(pool.Q, df)
    pool["I2_PCT"] = 100 * (1 - df / np.maximum(df, pool.Q))
    for model in ("fixed", "random"):
        prefix = f"gwama_{model}"
        args = [binaries["GWAMA"], "-i", "gwama.in", "-o", prefix, "-qt"]
        if model == "random":
            meta._random(pool, estimates, "dl")
            args.append("-r")
        execute(args, out, prefix + "_console", commands)
        native = _validate(out / (prefix + ".out"), pool, model == "random")
        # Preserve the original estimates in *.out and provide full-precision, independently
        # checked statistics for reuse by tools sensitive to the precision of the native TSV.
        z = abs(pool.BETA / pool.SE)
        pool["P"] = 2 * stats.norm.sf(z)
        pool["NEG_LOG10_P"] = -(np.log(2) + stats.norm.logsf(z)) / np.log(10)
        # GWAMA 2.2.2+dfsg-5 reports P=.025369 for Z=2.236068 (normal P=.0253473).
        # Check Z directly above. Check the printed P within half a hundredth of a
        # Z unit, allowing half a unit in the last printed decimal for small P.
        pool["P_GWAMA"] = native["p-value"]
        metrics[f"{model}_max_abs_p_diff"] = float((pool.P_GWAMA - pool.P).abs().max())
        lower = 2 * stats.norm.sf(z + 0.005) - 5.01e-7
        upper = 2 * stats.norm.sf(np.maximum(z - 0.005, 0)) + 5.01e-7
        if not pool.P_GWAMA.between(lower, upper).all():
            raise ValueError("GWAMA association P disagrees with the independent numerical check")
        pool.sort_values(["CHR", "POS", "SNP"]).to_csv(out / (prefix + ".tsv"), sep="\t")
        metrics[f"{model}_min_p"] = float(pool.P.min())
        metrics[f"{model}_p_underflow"] = int((pool.P == 0).sum())
    return dict(metrics, tau_method="dl", positive_tau2=int((pool.TAU2 > 0).sum()),
                effect_scale="log_odds" if study.outcome_type == "cc" else "linear")
