"""Two-stage association with explicitly registered cohorts and numeric covariates."""

import numpy as np
import pandas as pd

from .backends import execute
from .pipeline_config import REG_SET


def _phenotypes(paths, study):
    """Require one-to-one participant matching for this wrapper's complete-case contract."""
    def table(key):
        return pd.read_csv(paths[key], sep=r"\s+", dtype=str, keep_default_na=False)

    pheno = table("association_pheno")
    trait = study.phenotype_column
    if (list(pheno.columns[:2]) != ["FID", "IID"] or trait in ("FID", "IID")
            or trait not in pheno or pheno.empty or pheno.IID.duplicated().any()):
        raise ValueError("Expected FID IID and selected phenotype with unique IID")
    y = pheno[trait].to_numpy(float)
    if not np.isfinite(y).all() or np.ptp(y) == 0 or (y == -9).any():
        raise ValueError("Require a varying complete phenotype with no -9 sentinel")
    if study.outcome_type == "cc" and set(y) != {0, 1}:
        raise ValueError("Require 0/1 control/case coding")
    ids = ["FID", "IID"]
    if "association_covariates" in paths:
        cov = table("association_covariates")
        if (list(cov.columns[:2]) != ids or len(cov.columns) < 3 or cov.IID.duplicated().any()
                or set(cov.IID) != set(pheno.IID) or trait in cov):
            raise ValueError("Covariates must match unique phenotype IDs")
        pheno = pheno[ids + [trait]].merge(cov, on=ids, validate="one_to_one")
        x = cov.iloc[:, 2:].to_numpy(float)
        if (len(pheno) != len(cov) or not np.isfinite(x).all() or (x == -9).any()
                or np.linalg.matrix_rank(np.column_stack([np.ones(len(x)), x])) < x.shape[1] + 1):
            raise ValueError("Invalid covariates or FID mismatch")
    else:
        pheno = pheno[ids + [trait]]
    for key in ("bfile.fam", "test_bfile.fam"):
        if key in paths:
            fam = pd.read_csv(paths[key], sep=r"\s+", header=None, usecols=[0, 1],
                              dtype=str, keep_default_na=False, names=ids)
            if fam.IID.duplicated().any() or len(pheno[ids].merge(fam, on=ids)) != len(y):
                raise ValueError("Every phenotype ID must match the PLINK family file")
    return pheno


def _require(path):
    if not path.is_file() or not path.stat().st_size:
        raise ValueError(f"Backend did not produce {path.name}")


def regenie(paths, study, binaries, out, commands):
    pheno = _phenotypes(paths, study)
    trait = study.phenotype_column
    base = ["--phenoFile", str(paths["association_pheno"]), "--phenoCol", trait,
            "--bt" if study.outcome_type == "cc" else "--qt", "--threads", str(study.threads),
            "--bsize", str(study.regenie_block)]
    if "association_covariates" in paths:
        base += ["--covarFile", str(paths["association_covariates"])]
    prefix = str(paths["bfile.bed"].with_suffix(""))
    exe = binaries["regenie"]
    execute([exe, "--step", "1", "--bed", prefix, *base, "--lowmem",
             "--lowmem-prefix", "ridge", "--out", "fit"], out, "regenie_step1", commands)
    pred = out / "fit_pred.list"
    _require(pred)
    # REGENIE writes an absolute path into the staging area. Make it portable across publication.
    label, loco = pred.read_text(encoding="utf8").strip().split(maxsplit=1)
    loco = (out / loco).resolve()
    if label != trait or loco.parent != out or loco.suffix != ".loco":
        raise ValueError("Unexpected REGENIE prediction list")
    _require(loco)
    pred.write_text(f"{trait} {loco.name}\n", encoding="utf8")
    second = str(paths.get("test_bfile.bed", paths["bfile.bed"]).with_suffix(""))
    args = [exe, "--step", "2", "--bed", second, *base, "--pred", pred.name, "--out", "assoc"]
    if study.outcome_type == "cc":
        args += ["--firth", "--approx"]
    if study.regenie_sets:
        for flag, key in zip(["--set-list", "--anno-file", "--mask-def"], REG_SET, strict=True):
            args += [flag, str(paths[key])]
        args += ["--aaf-bins", str(study.set_max_maf), "--build-mask", "max"]
    execute(args, out, "regenie_step2", commands)
    result = out / f"assoc_{trait}.regenie"
    _require(result)
    n, missing, peak = 0, 0, 0.
    for frame in pd.read_csv(result, sep=r"\s+", chunksize=100000, comment="#"):
        lp = pd.to_numeric(frame.LOG10P, errors="raise")
        valid = lp.dropna()
        if ((valid < 0).any() or not np.isfinite(valid).all()
                or not frame.loc[valid.index, "N"].between(1, len(pheno)).all()):
            raise ValueError("Invalid REGENIE test statistic or sample count")
        missing += int(lp.isna().sum())
        if len(valid):
            n += len(valid)
            peak = max(peak, float(valid.max()))
    if not n:
        raise ValueError("No estimable REGENIE tests")
    return {"mode": "set" if study.regenie_sets else "single", "phenotypes_supplied": len(pheno),
            "outcome_type": study.outcome_type, "tested": n, "missing_tests": missing,
            "max_log10p": peak, "covariates": pheno.shape[1] - 3}


def saige_gene(paths, study, binaries, out, commands):
    pheno = _phenotypes(paths, study)
    trait = study.phenotype_column
    sparse = [f"--sparseGRMFile={paths['sparse_grm']}", f"--sparseGRMSampleIDFile={paths['sparse_ids']}"]
    first = [binaries["Rscript"], binaries["saige_step1"], *sparse, "--useSparseGRMtoFitNULL=TRUE",
             f"--plinkFile={paths['bfile.bed'].with_suffix('')}", f"--phenoFile={out / 'saige_input.tsv'}",
             f"--phenoCol={trait}", "--sampleIDColinphenoFile=IID",
             "--traitType=" + ("binary" if study.outcome_type == "cc" else "quantitative"),
             "--isCateVarianceRatio=TRUE", "--useSparseGRMforVarRatio=TRUE", "--LOCO=FALSE", f"--nThreads={study.threads}",
             f"--outputPrefix={out / 'null_model'}"]
    if len(pheno.columns) > 3:
        first.append("--covarColList=" + ",".join(pheno.columns[3:]))
    temp = out / "saige_input.tsv"
    try:
        pheno.to_csv(temp, sep="\t", index=False)
        execute(first, out, "saige_step1", commands)
    finally:
        temp.unlink(missing_ok=True)
    for suffix in (".rda", ".varianceRatio.txt"):
        _require(out / ("null_model" + suffix))
    second = [binaries["Rscript"], binaries["saige_step2"], *sparse,
              f"--GMMATmodelFile={out / 'null_model.rda'}",
              f"--varianceRatioFile={out / 'null_model.varianceRatio.txt'}",
              f"--vcfFile={paths['saige_vcf']}", f"--vcfFileIndex={paths['saige_vcf.csi']}",
              "--vcfField=GT", f"--chrom={study.saige_chrom}", f"--groupFile={paths['saige_groups']}",
              f"--annotation_in_groupTest={study.saige_annotations}",
              f"--maxMAF_in_groupTest={study.set_max_maf}", "--LOCO=FALSE", "--is_fastTest=TRUE",
              "--is_output_markerList_in_groupTest=TRUE", f"--SAIGEOutputFile={out / 'saige.tsv'}"]
    execute(second, out, "saige_step2", commands)
    result = pd.read_csv(out / "saige.tsv", sep=r"\s+")
    if not {"Region", "Group", "Pvalue", "Pvalue_Burden", "Pvalue_SKAT"} <= set(result):
        raise ValueError("Unexpected SAIGE-GENE+ columns")
    summary = {"phenotypes_supplied": len(pheno), "outcome_type": study.outcome_type,
               "regions": int(result.Region.nunique()), "rows": len(result)}
    for name, col in [("skato", "Pvalue"), ("skat", "Pvalue_SKAT"), ("burden", "Pvalue_Burden")]:
        values = pd.to_numeric(result[col], errors="raise").dropna()
        if not values.between(0, 1).all():
            raise ValueError("Invalid SAIGE-GENE+ P value")
        summary[name + "_reported"] = len(values)
        summary[name + "_min_p"] = float(values.min()) if len(values) else None
    if not summary["skato_reported"]:
        raise ValueError("No estimable SAIGE-GENE+ results")
    return summary
