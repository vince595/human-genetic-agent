"""Registered RVTESTS range tests on pre-QCed, indexed autosomal VCFs."""

import gzip
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from .analysis import numeric, read_table
from .backends import execute
from .burden import _sample_table

OUTPUTS = {
    "skat": ("rv.Skat.assoc", "Pvalue"),
    "skato": ("rv.SkatO.assoc", "Pvalue"),
    "cmc": ("rv.CMC.assoc", "Pvalue"),
    "zeggini": ("rv.Zeggini.assoc", "Pvalue"),
    "exactCMC": ("rv.CMCFisherExact.assoc", "PvalueTwoSide"),
}


def _samples(vcf):
    with gzip.open(vcf, "rt", encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("#CHROM\t"):
                ids = line.rstrip("\r\n").split("\t")[9:]
                if ids and len(set(ids)) == len(ids) and all(
                    re.fullmatch(r"[A-Za-z0-9_.:-]+", i) for i in ids
                ):
                    return ids
                break
    raise ValueError("Expected VCF header with unique, nonempty sample IDs")


def _sets(path):
    groups = {}
    with path.open(encoding="utf-8-sig") as stream:
        for line in stream:
            fields = line.split()
            if not fields:
                continue
            if len(fields) != 2 or not re.fullmatch(r"[A-Za-z0-9_.:-]+", fields[0]):
                raise ValueError("Expected SET and chrom:start-end intervals without a header")
            name, ranges = fields
            if name in groups:
                raise ValueError("Duplicate RVTESTS set")
            previous = (0, 0)
            for interval in ranges.split(","):
                if not re.fullmatch(r"[1-9]\d?:[1-9]\d*-[1-9]\d*", interval):
                    raise ValueError("Invalid autosomal interval in RVTESTS set")
                chrom, start, end = map(int, re.split("[:-]", interval))
                if chrom > 22 or start > end or end >= 2**29 or (chrom, start) <= previous:
                    raise ValueError("Require sorted, disjoint 1-based Tabix intervals per set")
                previous = chrom, end
            groups[name] = ranges
    if not groups:
        raise ValueError("No RVTESTS sets")
    return groups


def _summarize(out, study, groups, n):
    filename, p_col = OUTPUTS[study.rvtests_test]
    raw = read_table(out / filename)
    if not {"Range", "N_INFORMATIVE", "NumVar", "NumPolyVar", p_col} <= set(raw):
        raise ValueError("Unexpected RVTESTS output columns")
    if raw.Range.duplicated().any() or not set(raw.Range) <= set(groups):
        raise ValueError("Unexpected or duplicated RVTESTS result sets")
    counts = numeric(raw[["N_INFORMATIVE", "NumVar", "NumPolyVar"]])
    if (np.any(counts[:, 0] != n) or np.any(counts % 1) or np.any(counts[:, 1:] < 0)
            or np.any(counts[:, 2] > counts[:, 1])):
        raise ValueError("RVTESTS sample loss or inconsistent variant counts")
    p = pd.to_numeric(raw[p_col].replace({"NA": np.nan, ".": np.nan}), errors="raise")
    if not p.dropna().between(0, 1).all() or not p.notna().any():
        raise ValueError("Invalid or absent RVTESTS P values")
    if ((counts[:, 2] == 0) & p.notna()).any():
        raise ValueError("RVTESTS reported a P value without polymorphic variants")
    result = raw[["Range", "N_INFORMATIVE", "NumVar", "NumPolyVar"]].copy()
    if study.rvtests_test in ("skat", "skato"):
        for column in (["Q", "rho"] if study.rvtests_test == "skato" else ["Q"]):
            values = pd.to_numeric(raw[column].replace("NA", np.nan), errors="raise")
            valid = values[p.notna()]
            if not np.isfinite(valid).all() or (valid < 0).any() or (column == "rho" and (valid > 1).any()):
                raise ValueError("Invalid RVTESTS kernel statistics")
            result[column] = values
    result["P"] = p
    result = result.set_index("Range").reindex(list(groups)).rename_axis("SET")
    result["STATUS"] = np.select(
        [result.N_INFORMATIVE.isna(), result.P.isna()],
        ["not_returned", "not_estimable"], default="tested",
    )
    tested = result.P.notna()
    result.loc[tested, "Q_BH"] = stats.false_discovery_control(result.loc[tested, "P"].to_numpy())
    result.sort_values("P").to_csv(out / "rvtests.tsv", sep="\t")
    return {
        "test": study.rvtests_test, "outcome_type": study.outcome_type,
        "max_maf": study.rvtests_max_maf, "samples": n,
        "tested_sets": int(tested.sum()), "skipped_sets": int((~tested).sum()),
        "bh_lt_05": int((result.Q_BH < 0.05).sum()), "min_p": float(p.min()),
    }


def run_rvtests(paths, study, binary, out: Path, commands):
    vcf = paths["rvtests_vcf"]
    groups = _sets(paths["rvtests_sets"])
    samples = _samples(vcf)
    y = _sample_table(paths["burden_pheno"], samples, phenotype=True).ravel()
    if study.outcome_type == "cc":
        if set(y) != {0, 1}:
            raise ValueError("RVTESTS cc requires both 0 and 1")
        y = y + 1  # PLINK PED uses control=1, case=2.
    elif -9 in y or np.ptp(y) == 0:
        raise ValueError("Avoid constant phenotypes and the PLINK missing code -9")
    ped = pd.DataFrame({"FID": samples, "IID": samples, "PAT": 0, "MAT": 0, "SEX": 0, "Y": y})
    command = [
        binary, "--noweb", "--inVcf", str(vcf), "--pheno", "rv.ped",
        "--setFile", "rv.set",
        "--kernel" if study.rvtests_test in ("skat", "skato") else "--burden", study.rvtests_test,
        "--freqUpper", str(study.rvtests_max_maf), "--impute", "drop", "--out", "rv",
    ]
    if study.outcome_type == "quant":
        command.append("--qtl")
    cov = None
    if "covariates" in paths:
        values = _sample_table(paths["covariates"], samples)
        design = np.column_stack((np.ones(len(samples)), values))
        if (-9 in values or len(samples) <= design.shape[1] + 1
                or np.linalg.matrix_rank(design) < design.shape[1]):
            raise ValueError("Check RVTESTS covariate rank, sample size and missing code -9")
        names = [f"C{i}" for i in range(values.shape[1])]
        cov = pd.concat([ped[["FID", "IID"]], pd.DataFrame(values, columns=names)], axis=1)
        command += ["--covar", "rv.cov", "--covar-name", ",".join(names)]
    (out / "rv.set").write_text(
        "".join(f"{k}\t{v}\n" for k, v in groups.items()), encoding="ascii", newline="\n"
    )
    try:
        ped.to_csv(out / "rv.ped", sep="\t", index=False, header=False, lineterminator="\n")
        if cov is not None:
            cov.to_csv(out / "rv.cov", sep="\t", index=False, lineterminator="\n")
        execute(command, out, "rvtests_process", commands)
    finally:
        for name in ("rv.ped", "rv.cov"):
            (out / name).unlink(missing_ok=True)
    return _summarize(out, study, groups, len(samples))
