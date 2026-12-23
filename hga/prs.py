"""Fit summary-based weights and/or project aligned effects onto a separate cohort."""

import os
import re
import shutil
import sys
from pathlib import Path
from typing import Annotated, Literal

import numpy as np
import pandas as pd
from pydantic import BaseModel, Field

from .analysis import read_table, validate_coordinates, validate_variants
from .bayes import posterior_metrics


class Fields(BaseModel):
    prs_target: str | None = None
    prs_target_build: Literal["GRCh37", "GRCh38"] | None = None
    prs_target_ancestry: str | None = None
    prs_weights: str | None = None
    prs_min_match: float = Field(default=0.9, gt=0, le=1, allow_inf_nan=False)
    prs_ldpanel: str | None = None
    prs_n_gwas: int | None = Field(default=None, gt=2)
    prs_chromosomes: list[Annotated[int, Field(ge=1, le=22)]] = Field(
        default_factory=lambda: list(range(1, 23)), min_length=1, max_length=22
    )
    prs_phi: float | None = Field(default=None, gt=0, allow_inf_nan=False)
    prs_eigen: str | None = None
    prs_annot: str | None = None


TARGET = ["prs_target", "prs_target_build", "prs_target_ancestry", "ancestry"]
LD = ["ld_build", "ld_ancestry"]
TASKS = {
    "prs_score": ("PLINK 2 weighted sums from existing effects", [], [*TARGET, "prs_weights"]),
    "prs_sbayesr": ("GCTB SBayesR weights and PLINK 2 scores", ["sbayesr"], TARGET),
    "sbayesrc": (
        "GCTB summary imputation and SBayesRC with functional annotations",
        ["gwas"],
        ["ancestry", *LD, "prs_eigen", "prs_annot"],
    ),
    "prs_sbayesrc": (
        "PLINK 2 scores from GCTB SBayesRC posterior effects",
        ["sbayesrc"],
        TARGET,
    ),
    "prs_cs": (
        "PRS-CS posterior effects and PLINK 2 scores",
        ["gwas"],
        [*TARGET, *LD, "prs_ldpanel", "prs_n_gwas"],
    ),
}
TOOLS = {task: "gctb" if task == "sbayesrc" else "plink2" for task in TASKS}
RESOURCES = {
    "prs_target": "Scoring cohort PLINK BED/BIM/FAM prefix, separate from LD inputs",
    "prs_weights": "Signed SNP CHR POS EA NEA BETA weights or a GCTB .snpRes",
    "prs_eigen": "GCTB ldm.info adjacent to snp.info and block*.eigen.bin",
    "prs_annot": "GCTB SNP annotation matrix including the intercept",
    "prs_ldpanel": "PRS-CS snpinfo_1kg_hm3 or snpinfo_ukbb_hm3 with chromosome HDF5 files",
}
SUFFIXES = {"prs_target": [".bed", ".bim", ".fam"]}
SCORE = r"(?<![a-z])prs(?![a-z]|[ _-]?cs)|polygenic (?:risk )?scores?|多基因(?:风险)?评分|plink2.{0,10}score"
PROJECT = rf"(?:{SCORE}|(?<!ld )scor(?:e|ing)|评分)"
EXISTING = r"(?:snpres|(?:existing|published|provided).{0,20}weights?|已有.{0,12}权重)"
INTENTS = {
    "prs_score": SCORE + rf"|^(?=.*{EXISTING}).*{PROJECT}",
    "prs_cs": r"prs[ _-]?cs(?![a-z])",
    "sbayesrc": rf"^(?!.*{EXISTING}).*sbayes[ _-]?rc(?![a-z])",
    "prs_sbayesrc": rf"^(?!.*{EXISTING})(?=.*{PROJECT}).*sbayes[ _-]?rc(?![a-z])",
    "prs_sbayesr": rf"^(?!.*(?:{EXISTING}|prs[ _-]?cs))(?=.*{PROJECT})"
    r"(?:.*sbayes[ _-]?r(?![a-z])|(?!.*bayes).*gctb)",
}


def _companions(paths, key, names, errors):
    # The planner already resolved the index inside the workspace. The upstream
    # programs derive these exact siblings from its directory, so reject redirects.
    for name in names:
        file = paths[key].parent / name
        if file.resolve() != file or not file.is_file() or not file.stat().st_size:
            errors.append(f"Missing, empty or redirected {key} companion {name}")
        else:
            paths[f"{key}/{name}"] = file


def _eigen_blocks(index):
    blocks = set()
    with index.open(encoding="utf-8") as f:
        next(f, None)
        for line in f:
            row = line.split()
            if not row:
                continue
            if (
                len(row) != 7
                or not re.fullmatch(r"[1-9][0-9]{0,7}", row[0])
                or row[0] in blocks
                or len(blocks) >= 10000
            ):
                raise ValueError("Invalid GCTB ldm.info block table")
            blocks.add(row[0])
    if not blocks:
        raise ValueError("Empty GCTB ldm.info block table")
    return ["snp.info", *(f"block{i}.eigen.bin" for i in sorted(blocks))]


def check(root, study, steps, paths, binaries, errors):
    if not TASKS.keys() & set(steps):
        return
    if any(step.startswith("prs_") for step in steps) and study.prs_target_build != study.build:
        errors.append("PRS target and source genome builds differ")
    if {"prs_cs", "sbayesrc"}.intersection(steps) and (
        study.ld_build != study.build or study.ld_ancestry != study.ancestry
    ):
        errors.append("PRS LD build and ancestry must match the discovery GWAS")
    if "sbayesrc" in steps:
        if study.burn_in >= study.chain_length:
            errors.append("burn_in must be smaller than chain_length")
        if "prs_eigen" in paths:
            try:
                if paths["prs_eigen"].name != "ldm.info":
                    raise ValueError("prs_eigen must point to GCTB ldm.info")
                _companions(paths, "prs_eigen", _eigen_blocks(paths["prs_eigen"]), errors)
            except (OSError, ValueError) as exc:
                errors.append(str(exc))
    if "prs_cs" not in steps:
        return
    python = shutil.which(os.getenv("HGA_PRSCS_PYTHON", sys.executable))
    if not python:
        errors.append("Invalid HGA_PRSCS_PYTHON")
    else:
        binaries["prscs_python"] = str(Path(python).absolute())
    script = Path(os.getenv("HGA_PRSCS", "")).resolve()
    if not script.is_file():
        errors.append("Set HGA_PRSCS to a trusted local PRScs.py")
    else:
        binaries["prscs"] = str(script)
        for name in ("parse_genet.py", "mcmc_gtb.py", "gigrnd.py"):
            module = script.with_name(name)
            if module.is_file():
                binaries["prscs_" + name] = str(module)
            else:
                errors.append("Missing PRS-CS module " + name)
    if len(set(study.prs_chromosomes)) != len(study.prs_chromosomes):
        errors.append("Duplicate PRS-CS chromosome")
    if "prs_ldpanel" in paths:
        index = paths["prs_ldpanel"]
        match = re.fullmatch(r"ldblk_(1kg|ukbb)_(afr|amr|eas|eur|sas)", index.parent.name)
        if (
            not match
            or index.name != f"snpinfo_{match[1]}_hm3"
            or match[2] != (study.ld_ancestry or "").lower()
        ):
            errors.append("Use matching ldblk_{1kg|ukbb}_{population}/snpinfo_{1kg|ukbb}_hm3")
        else:
            names = [f"ldblk_{match[1]}_chr{i}.hdf5" for i in study.prs_chromosomes]
            _companions(paths, "prs_ldpanel", names, errors)


def _ambiguous(df):
    return (df.EA + df.NEA).isin(["AT", "TA", "GC", "CG"])


def _cs(paths, study, binaries, out, commands):
    from .backends import execute

    summary = pd.read_csv(
        out / "gwas.tsv",
        sep="\t",
        dtype=str,
        keep_default_na=False,
        usecols=["CHR", "POS", "SNP", "EA", "NEA", "BETA", "SE"],
    )
    selected = summary.CHR.astype(int).isin(study.prs_chromosomes)
    subset = summary[selected & ~_ambiguous(summary)]
    counts = {
        "discovery_snps_selected_chromosomes": int(selected.sum()),
        "pre_fit_ambiguous_removed": int(selected.sum()) - len(subset),
    }
    del selected, summary
    if set(subset.CHR.astype(int)) != set(study.prs_chromosomes):
        raise ValueError("Each requested PRS-CS chromosome needs non-ambiguous summary variants")
    subset[["SNP", "EA", "NEA", "BETA", "SE"]].to_csv(
        out / "prscs.txt", sep="\t", index=False, header=["SNP", "A1", "A2", "BETA", "SE"]
    )
    args = [
        binaries["prscs_python"],
        binaries["prscs"],
        "--ref_dir=" + str(paths["prs_ldpanel"].parent),
        "--bim_prefix=" + str(paths["prs_target.bim"].with_suffix("")),
        "--sst_file=prscs.txt",
        f"--n_gwas={study.prs_n_gwas}",
        "--chrom=" + ",".join(map(str, study.prs_chromosomes)),
        f"--seed={study.seed}",
        "--beta_std=FALSE",
        "--out_dir=prscs",
    ]
    if study.prs_phi is not None:
        args.append(f"--phi={study.prs_phi}")
    execute(args, out, "prscs_fit", commands)
    frames = []
    for chrom in study.prs_chromosomes:
        files = list(out.glob(f"prscs_pst_eff_*_chr{chrom}.txt"))
        if len(files) != 1:
            raise ValueError(f"Missing or ambiguous PRS-CS posterior for chromosome {chrom}")
        data = pd.read_csv(files[0], sep=r"\s+", dtype=str, header=None, keep_default_na=False)
        data.columns = ["CHR", "SNP", "POS", "EA", "NEA", "BETA"]
        if data.empty or not data.CHR.eq(str(chrom)).all():
            raise ValueError("Invalid PRS-CS posterior chromosome")
        frames.append(data)
    weights = pd.concat(frames, ignore_index=True)
    if (
        not weights.set_index(["CHR", "POS", "SNP"])
        .index.isin(subset.set_index(["CHR", "POS", "SNP"]).index)
        .all()
    ):
        raise ValueError("PRS-CS posterior coordinates disagree with the discovery GWAS")
    return weights, counts


def _sbayesrc(paths, study, binaries, out, commands):
    from .backends import execute

    prefix = [
        binaries["gctb"],
        "--ldm-eigen",
        str(paths["prs_eigen"].parent),
        "--thread",
        str(study.threads),
        "--gwas-summary",
    ]
    execute(prefix + ["gwas.ma", "--impute-summary", "--out", "rc"], out, "rc_impute", commands)
    if not (out / "rc.imputed.ma").stat().st_size:
        raise ValueError("Empty SBayesRC imputation output")
    execute(
        prefix
        + [
            "rc.imputed.ma",
            "--sbayes",
            "RC",
            "--annot",
            str(paths["prs_annot"]),
            "--chain-length",
            str(study.chain_length),
            "--burn-in",
            str(study.burn_in),
            "--seed",
            str(study.seed),
            "--out",
            "sbayesrc",
        ],
        out,
        "rc_fit",
        commands,
    )
    return posterior_metrics(out, "sbayesrc", study, "SBayesRC")


def _read_weights(path):
    if path.suffix.lower() == ".snpres":
        names = {
            "Name": "SNP",
            "Chrom": "CHR",
            "Position": "POS",
            "A1": "EA",
            "A2": "NEA",
            "A1Effect": "BETA",
        }
        return pd.read_csv(
            path, sep=r"\s+", dtype=str, keep_default_na=False, usecols=list(names)
        ).rename(columns=names)
    return read_table(path)


def _match(weights, target, minimum):
    fields = ["SNP", "CHR", "POS", "EA", "NEA", "BETA"]
    if weights.empty or not set(fields) <= set(weights):
        raise ValueError("PRS weights require SNP CHR POS EA NEA BETA")
    weights = weights[fields].copy()
    validate_coordinates(weights, "SNP", "POS")
    validate_variants(weights)
    weights["BETA"] = pd.to_numeric(weights.BETA, errors="coerce")
    if not np.isfinite(weights.BETA).all():
        raise ValueError("Nonfinite PRS weights")
    ambiguous = _ambiguous(weights)
    eligible = weights[~ambiguous]
    joint = eligible.merge(target, on="SNP", validate="one_to_one")
    if joint.empty or len(joint) / len(eligible) < minimum:
        raise ValueError("Insufficient eligible PRS variants matched to the target cohort")
    alleles = ((joint.EA == joint.A1) & (joint.NEA == joint.A2)) | (
        (joint.EA == joint.A2) & (joint.NEA == joint.A1)
    )
    if not (alleles & (joint.CHR == joint.chrom) & (joint.POS == joint.bp)).all():
        raise ValueError("PRS allele or coordinate conflict in the target cohort")
    if not joint.BETA.ne(0).any():
        raise ValueError("No nonzero matched PRS weights")
    return joint[fields], {
        "input_weights": len(weights),
        "ambiguous_removed": int(ambiguous.sum()),
        "matched": len(joint),
        "match_fraction": len(joint) / len(eligible),
    }


def run(task, paths, study, binaries, out, commands):
    from .backends import execute

    if task == "sbayesrc":
        return _sbayesrc(paths, study, binaries, out, commands)

    def read(path):
        return pd.read_csv(path, sep=r"\s+", dtype=str, header=None, keep_default_na=False)

    target = read(paths["prs_target.bim"])
    target.columns = ["chrom", "SNP", "cm", "bp", "A1", "A2"]
    fam = read(paths["prs_target.fam"])
    if (
        fam.shape[1] != 6
        or fam.duplicated([0, 1]).any()
        or target.SNP.duplicated().any()
        or not target.chrom.isin([str(n) for n in range(1, 23)]).all()
    ):
        raise ValueError("Use unique PRS target IDs and numeric autosomal chromosomes")
    target[["chrom", "bp"]] = target[["chrom", "bp"]].astype("int64")
    with paths["prs_target.bed"].open("rb") as bed:
        if bed.read(3) != b"\x6c\x1b\x01" or os.fstat(bed.fileno()).st_size != (
            3 + len(target) * ((len(fam) + 3) // 4)
        ):
            raise ValueError("PRS BED header or dimensions disagree with BIM/FAM")
    fit_counts = {}
    if task == "prs_cs":
        weights, fit_counts = _cs(paths, study, binaries, out, commands)
    else:
        if task in {"prs_sbayesrc", "prs_sbayesr"}:
            file = out / (task.removeprefix("prs_") + ".snpRes")
        else:
            file = paths["prs_weights"]
        weights = _read_weights(file)
    aligned, metrics = _match(weights, target, study.prs_min_match)
    metrics.update(fit_counts)
    filename = task + ".weights.tsv"
    aligned.to_csv(out / filename, sep="\t", index=False)
    args = [
        binaries["plink2"],
        "--bfile",
        str(paths["prs_target.bed"].with_suffix("")),
        "--score",
        filename,
        "1",
        "4",
        "6",
        "header-read",
        "list-variants",
        "cols=fid,nallele,scoresums",
        "--threads",
        str(study.threads),
        "--out",
        task,
    ]
    execute(args, out, task + "_score", commands)
    used = read(out / f"{task}.sscore.vars")
    if used.shape != (len(aligned), 1) or set(used[0]) != set(aligned.SNP):
        raise ValueError("PLINK 2 used an unexpected set of PRS variants")
    scores = pd.read_csv(out / f"{task}.sscore", sep=r"\s+", dtype=str, keep_default_na=False)
    if (
        len(scores) != len(fam)
        or set(zip(scores["#FID"], scores.IID)) != set(zip(fam[0], fam[1]))
        or not np.isfinite(scores.BETA_SUM.astype(float)).all()
        or not scores.ALLELE_CT.astype(int).between(1, 2 * len(aligned)).all()
    ):
        raise ValueError("Invalid PLINK 2 sample IDs, allele counts or scores")
    return dict(
        metrics,
        samples=len(scores),
        score_column="BETA_SUM",
        cross_ancestry=study.ancestry != study.prs_target_ancestry,
        min_called_fraction=float(scores.ALLELE_CT.astype(int).min() / (2 * len(aligned))),
    )
