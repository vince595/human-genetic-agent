"""Harmonize GWAS cohorts and run fixed or random effects, METAL or PLINK 1.9 meta-analysis."""

import hashlib
import re
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Literal

import numpy as np
import pandas as pd
from pydantic import BaseModel, Field
from scipy import stats

from .analysis import gwas


class Fields(BaseModel):
    summary_from: Literal["meta_ivw", "meta_random", "metal", "plink_meta", "gwama"] | None = None
    meta_tau: Literal["dl", "pm"] = "dl"
    meta_studies: list[str] = Field(default_factory=list)
    meta_overlap: Literal["independent", "estimate"] | None = None
    meta_scheme: Literal["stderr", "samplesize"] = "stderr"


_REQUIRED = ["meta_studies", "meta_overlap", "outcome_type"]
TASKS = {
    "meta_ivw": ("Fixed-effect GWAS meta-analysis with Cochran Q and I²", [], _REQUIRED),
    "meta_random": ("Random-effects GWAS meta-analysis with fixed-effect comparison", [], _REQUIRED),
    "metal": ("METAL inverse-variance or sample-size weighted GWAS meta-analysis", [], _REQUIRED),
    "plink_meta": ("PLINK 1.9 fixed and random effects GWAS meta-analysis", [], _REQUIRED),
}
TOOLS = {"metal": "metal", "plink_meta": "plink"}
RESOURCES = {}
SUFFIXES = {}
INTENTS = {
    "meta_random": r"meta_random|(?:random[ -]?effects?|随机效应|paule.mandel|dersimonian)",

    "meta_ivw": (r"meta_ivw|^(?!.*(?:plink|(?<![a-z])metal(?![a-z]))).*"
                 r"(?:gwas[\s_-]*meta(?![a-z])|gwas[\s_-]*荟萃分析|meta[ _-]?analysis of gwas)"),
    "metal": r"(?<![a-z])metal(?![a-z])",
    "plink_meta": r"plink(?!2).{0,24}(?:meta(?![a-z])|荟萃分析)|(?:meta.analysis|gwas.meta|荟萃分析).{0,24}plink(?!2)",
}


def check(root, study, steps, paths, binaries, errors):
    selected = set(steps) & TASKS.keys()
    if not selected:
        return
    if len(study.meta_studies) < 2:
        errors.append("meta_studies requires at least two GWAS summary files")
    if study.meta_scheme != "stderr" and selected != {"metal"}:
        errors.append("Only METAL supports meta_scheme=samplesize")
    if study.meta_overlap == "estimate" and (
        selected != {"metal"} or study.meta_scheme != "samplesize"
    ):
        errors.append("Overlap estimation requires METAL with meta_scheme=samplesize")
    seen = set()
    for i, value in enumerate(study.meta_studies):
        path = (root / value).resolve()
        if (Path(value).anchor or not path.is_relative_to(root)
                or not path.is_file() or not path.stat().st_size):
            errors.append(f"Missing, empty or out-of-workspace file for meta_studies[{i}]")
        elif path in seen:
            errors.append("Duplicate meta_studies input")
        else:
            paths[f"meta_studies[{i}]"] = path
            seen.add(path)


def _cohort(path, out):
    # Reuse GWAS field aliases and the QC contract without replacing another task's gwas.tsv.
    with TemporaryDirectory(dir=out) as tmp:
        df, qc = gwas(path, Path(tmp))
        with (Path(tmp) / "gwas.tsv").open("rb") as stream:
            fingerprint = hashlib.file_digest(stream, "sha256").digest()
    df = df.loc[~(df.EA + df.NEA).isin(["AT", "TA", "CG", "GC"])].copy()
    if df.empty or not df.SNP.str.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.:+-]*").all():
        raise ValueError("Expected non-palindromic SNVs with simple SNP identifiers")
    # Once palindromes are removed, exactly one allele is A or T. No strand inference.
    swap = df.EA.isin(["C", "G"])
    df.loc[swap, ["EA", "NEA"]] = df.loc[swap, ["NEA", "EA"]].to_numpy()
    df.loc[swap, "BETA"] = -df.loc[swap, "BETA"]
    df.loc[swap, "EAF"] = 1 - df.loc[swap, "EAF"]
    return df.set_index("SNP"), fingerprint, qc["palindromic"], int(swap.sum())


def _combine(pool, df):
    """Online inverse-variance mean and weighted residual SS, one cohort at a time."""
    cols = ["CHR", "POS", "EA", "NEA"]
    current = df[cols].assign(
        K=1, N=df.N, EAF=df.EAF, EAF_MIN=df.EAF, EAF_MAX=df.EAF,
        W=1 / df.SE**2, BETA=df.BETA.astype(float), Q=0.0,
    )
    if pool is None:
        return current
    idx = pool.index.intersection(current.index)
    old, new = pool.loc[idx], current.loc[idx]
    if not (old[cols] == new[cols]).all().all():
        raise ValueError("Conflicting coordinates or alleles for shared SNP identifiers")
    w = old.W + new.W
    delta = new.BETA - old.BETA
    n = old.N + new.N
    pool.loc[idx, "BETA"] = old.BETA + delta * (new.W / w)
    pool.loc[idx, "Q"] = old.Q + delta**2 * (old.W / w) * new.W
    pool.loc[idx, "W"] = w
    pool.loc[idx, "N"] = n
    pool.loc[idx, "K"] = old.K + 1
    pool.loc[idx, "EAF"] = (old.EAF * old.N + new.EAF * new.N) / n
    pool.loc[idx, "EAF_MIN"] = np.minimum(old.EAF_MIN, new.EAF_MIN)
    pool.loc[idx, "EAF_MAX"] = np.maximum(old.EAF_MAX, new.EAF_MAX)
    return pd.concat([pool, current.loc[~current.index.isin(idx)]])


def _prepare(task, paths, study, out, estimates=None):
    names, seen, pool = [], set(), None
    palindromes = swaps = 0
    for i in range(len(study.meta_studies)):
        df, fingerprint, excluded, flipped = _cohort(paths[f"meta_studies[{i}]"], out)
        if fingerprint in seen:
            raise ValueError("Duplicate GWAS summaries after input normalization")
        seen.add(fingerprint)
        palindromes += excluded
        swaps += flipped
        if study.meta_scheme == "samplesize" and ((df.BETA == 0) & (df.P != 1)).any():
            raise ValueError("Sample-size weighting requires signed effects for P < 1")
        if estimates is not None:
            estimates.append(df[["BETA", "SE"]])
        pool = _combine(pool, df)
        if task in TOOLS:
            # Never put user-selected filenames into the METAL control language.
            name = f"{task}_cohort_{i + 1}.tsv"
            df.rename(columns={"POS": "BP", "EA": "A1", "NEA": "A2"}).to_csv(out / name, sep="\t")
            names.append(name)
    if pool.index.str.lower().duplicated().any():
        raise ValueError("Ambiguous SNP IDs differ only by case")
    if pool.K.max() < 2:
        raise ValueError("No non-palindromic variants shared by two or more studies")
    if not np.isfinite(pool[["W", "Q", "BETA", "N"]]).all().all() or (pool.W <= 0).any():
        raise ValueError("Numerically unstable GWAS statistics")
    pool["SE"] = 1 / np.sqrt(pool.W)
    return pool, names, {
        "studies": len(seen), "outcome_type": study.outcome_type, "scheme": study.meta_scheme,
        "overlap": study.meta_overlap, "palindromic_rows_removed": palindromes,
        "rows_reoriented": swaps, "singletons": int((pool.K == 1).sum()),
        "shared_variants": int((pool.K >= 2).sum()),
    }


def _metal(study, names, out, binaries, commands):
    from .backends import execute

    estimate = study.meta_overlap == "estimate"
    script = [
        "SEPARATOR TAB", "COLUMNCOUNTING STRICT", "MARKERLABEL SNP", "ALLELELABELS A1 A2",
        "EFFECTLABEL BETA", "STDERRLABEL SE", "PVALUELABEL P", "WEIGHTLABEL N",
        "TRACKPOSITIONS ON", "CHROMOSOMELABEL CHR", "POSITIONLABEL BP",
        "FREQLABEL EAF", "MINMAXFREQ ON", "SCHEME " + study.meta_scheme.upper(),
        "EFFECT_PRINT_PRECISION 12", "STDERR_PRINT_PRECISION 12",
    ]
    if estimate:
        script.append("OVERLAP ON")
    script.extend("PROCESSFILE " + name for name in names)
    script += ["OUTFILE metal .tbl", "ANALYZE" if estimate else "ANALYZE HETEROGENEITY", "QUIT"]
    (out / "metal.txt").write_text("\n".join(script) + "\n", encoding="ascii")
    execute([binaries["metal"], "metal.txt"], out, "metal", commands)
    log = (out / "metal.log").read_text(errors="replace")
    if re.search(r"(?i)error:|warning:|failed to open", log):
        raise ValueError("METAL reported errors or warnings. Review metal.log")
    if estimate and ("Samples overlap for " not in log or "Samples overlap for 0 marker" in log):
        raise ValueError("Missing or empty METAL overlap estimate. Review metal.log")
    return pd.read_csv(out / "metal1.tbl", sep="\t", dtype=str, keep_default_na=False).rename(
        columns={"MarkerName": "SNP", "Allele1": "A1", "Allele2": "A2",
                 "Chromosome": "CHR", "Position": "BP", "P-value": "P"}
    )


def _validate(result, expected, task, study):
    """Check marker coverage and effect scale even if the executable returned success."""
    result = result.set_index("SNP", verify_integrity=True)
    if len(result) != len(expected) or not result.index.isin(expected.index).all():
        raise ValueError("Incomplete or unexpected meta-analysis markers")
    result = result.loc[expected.index]
    if not ((result.CHR.astype(int) == expected.CHR) & (result.BP.astype(int) == expected.POS)
            & (result.A1.str.upper() == expected.EA) & (result.A2.str.upper() == expected.NEA)).all():
        raise ValueError("Unexpected meta-analysis coordinates or allele orientation")

    def numbers(column, lo=-np.inf, hi=np.inf):
        x = result[column].astype(float)
        if not np.isfinite(x).all() or not x.between(lo, hi).all():
            raise ValueError(f"Invalid meta-analysis result for {column}")
        return x

    numbers("P", 0, 1)
    if task == "metal":
        direction = result.Direction
        if (not direction.str.fullmatch(r"[?+0-]{" + str(len(study.meta_studies)) + "}").all()
                or not (direction.str.count(r"[^?]") == expected.K).all()):
            raise ValueError("METAL study coverage mismatch")
        if study.meta_overlap == "estimate":
            if (numbers("N") <= 0).any():
                raise ValueError("Invalid METAL adjusted N")
        else:
            numbers("HetPVal", 0, 1)
            numbers("HetISq", 0, 100)
            if not (numbers("HetDf") == expected.K - 1).all():
                raise ValueError("Unexpected METAL heterogeneity degrees of freedom")
        if study.meta_scheme == "samplesize":
            numbers("Zscore")
            if (numbers("Weight") <= 0).any():
                raise ValueError("Invalid METAL weight")
            return
        if (not np.allclose(numbers("Effect"), expected.BETA, rtol=1e-6, atol=1e-12)
                or not np.allclose(numbers("StdErr"), expected.SE, rtol=1e-6, atol=1e-12)
                or (numbers("StdErr") <= 0).any()):
            raise ValueError("METAL results disagree with the inverse-variance cross-check")
    else:
        binary = study.outcome_type == "cc"
        scale = "OR" if binary else "BETA"
        numbers("P(R)", 0, 1)
        numbers("Q", 0, 1)
        numbers("I", 0, 100)
        numbers(scale + "(R)", 0 if binary else -np.inf)
        beta = np.exp(expected.BETA) if binary else expected.BETA
        # PLINK 1.9 writes effects with four digits after the decimal point.
        if (not (numbers("N") == expected.K).all()
                or not np.allclose(numbers(scale), beta, rtol=1e-6, atol=5.01e-5)):
            raise ValueError("PLINK results disagree with the inverse-variance cross-check")


def _random_block(y, variance, df, q, method):
    """One SNP per row. Missing cohorts have infinite variance and zero weight."""
    w = 1.0 / variance
    total = w.sum(axis=1)
    if method == "dl":
        # Equivalent to sum(w) - sum(w²)/sum(w), without subtracting two large numbers.
        cross = (np.cumsum(w, axis=1)[:, :-1] * w[:, 1:]).sum(axis=1)
        denom = 2 * cross / total
        if (denom <= 0).any() or not np.isfinite(denom).all():
            raise ValueError("Unstable between-study variance denominator")
        tau = np.maximum(q - df, 0) / denom
    else:
        # Paule–Mandel solves Q(tau²) = K-1. Unweighted sample variance bounds the root.
        tau = np.zeros(len(y))
        idx = q > df
        if idx.any():
            effects, var, dof = y[idx], variance[idx], df[idx]
            center = effects.sum(axis=1) / (dof + 1)
            high = np.where(np.isfinite(var), (effects - center[:, None])**2, 0).sum(axis=1) / dof
            low = np.zeros_like(high)
            for _ in range(56):
                mid = (low + high) / 2
                weights = 1.0 / (var + mid[:, None])
                mean = (weights * effects).sum(axis=1) / weights.sum(axis=1)
                residual = (weights * (effects - mean[:, None])**2).sum(axis=1)
                low, high = np.where(residual > dof, mid, low), np.where(residual > dof, high, mid)
            tau[idx] = (low + high) / 2
            if not np.allclose(residual, dof, rtol=1e-7, atol=1e-10):
                raise ValueError("Paule-Mandel root failed to converge")
    weights = 1.0 / (variance + tau[:, None])
    total = weights.sum(axis=1)
    mean = (weights * y).sum(axis=1) / total
    se = 1 / np.sqrt(total)
    result = np.column_stack((mean, se, tau))
    if not np.isfinite(result).all() or (se <= 0).any():
        raise ValueError("Invalid random-effects estimate")
    return result


def _random(pool, estimates, method):
    results = np.empty((len(pool), 3))
    batch = max(1, 500_000 // len(estimates))
    for begin in range(0, len(pool), batch):
        part = pool.iloc[begin:begin + batch]
        block = np.stack([frame.reindex(part.index).to_numpy(float) for frame in estimates], axis=1)
        valid = np.isfinite(block[:, :, 1])
        if not np.array_equal(valid.sum(axis=1), part.K):
            raise ValueError("Inconsistent number of contributing cohorts")
        results[begin:begin + len(part)] = _random_block(
            np.where(valid, block[:, :, 0], 0.0),
            np.where(valid, block[:, :, 1]**2, np.inf),
            part.K.to_numpy() - 1, part.Q.to_numpy(), method,
        )
    pool["BETA_FIXED"], pool["SE_FIXED"] = pool.BETA, pool.SE
    pool["P_FIXED"] = 2 * stats.norm.sf(abs(pool.BETA / pool.SE))
    pool[["BETA", "SE", "TAU2"]] = results
    pool["TAU_METHOD"] = method
    pool["CI_LOWER"] = pool.BETA - stats.norm.ppf(.975) * pool.SE
    pool["CI_UPPER"] = pool.BETA + stats.norm.ppf(.975) * pool.SE


def run(task, paths, study, binaries, out, commands):
    from .backends import execute

    estimates = [] if task == "meta_random" else None
    pool, names, metrics = _prepare(task, paths, study, out, estimates)
    if task == "metal":
        result = _metal(study, names, out, binaries, commands)
        _validate(result, pool, task, study)
        if study.meta_scheme == "samplesize":
            shared = result.loc[result.SNP.isin(pool.index[pool.K >= 2])]
            shared.to_csv(out / "metal_shared.tsv", sep="\t", index=False)
            metrics["min_p"] = float(shared.P.astype(float).min())
            return metrics
    pool = pool.loc[pool.K >= 2].copy()
    if task == "plink_meta":
        mode = "qt" if study.outcome_type == "quant" else "logscale"
        execute([binaries["plink"], "--meta-analysis", *names, "+", mode, "study",
                 "--out", "plink_meta"], out, "plink_meta_console", commands)
        result = pd.read_csv(out / "plink_meta.meta", sep=r"\s+", dtype=str, keep_default_na=False)
        _validate(result, pool, task, study)
    if estimates is not None:
        _random(pool, estimates, study.meta_tau)
        metrics.update(tau_method=study.meta_tau, positive_tau2=int((pool.TAU2 > 0).sum()),
                       k_min=int(pool.K.min()), k_max=int(pool.K.max()))
    pool["P"] = 2 * stats.norm.sf(abs(pool.BETA / pool.SE))
    pool["NEG_LOG10_P"] = -(np.log(2) + stats.norm.logsf(abs(pool.BETA / pool.SE))) / np.log(10)
    df = pool.K - 1
    pool["P_HET"] = stats.chi2.sf(pool.Q, df)
    pool["I2_PCT"] = 100 * (1 - df / np.maximum(df, pool.Q))
    filename = "meta_random.tsv" if task == "meta_random" else f"{task}_fixed.tsv"
    pool.drop(columns="W").sort_values(["CHR", "POS", "SNP"]).to_csv(out / filename, sep="\t")
    return dict(metrics, min_p=float(pool.P.min()), p_underflow=int((pool.P == 0).sum()))
