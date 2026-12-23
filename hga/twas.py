"""Summary TWAS with operator-installed FUSION and MetaXcan programs."""

import gzip
import json
import os
import re
import shutil
import sqlite3
from contextlib import closing
from pathlib import Path
from typing import Literal

import numpy as np
import pandas as pd
from pydantic import BaseModel, Field


class Fields(BaseModel):
    twas_build: Literal["GRCh37", "GRCh38"] | None = None
    fusion_weights: str | None = None
    fusion_chrom: int | None = Field(default=None, ge=1, le=22)
    fusion_model: Literal["blup", "lasso", "top1", "enet"] | None = None
    predixcan_model: str | None = None
    predixcan_covariance: str | None = None
    multixcan_models: str | None = None
    multixcan_covariance: str | None = None
    metaxcan_snp_key: Literal["rsid", "varID"] = "rsid"
    metaxcan_h2: float | None = Field(default=None, gt=0, le=1, allow_inf_nan=False)
    metaxcan_n: int | None = Field(default=None, ge=3)
    multixcan_condition: float = Field(default=30.0, gt=1, allow_inf_nan=False)


_COMMON = ["ancestry", "ld_ancestry", "ld_build", "twas_build"]
TASKS = {
    "fusion": ("FUSION chromosome-level TWAS", ["gwas"],
               [*_COMMON, "bfile", "fusion_chrom", "fusion_weights"]),
    "spredixcan": ("S-PrediXcan single-tissue TWAS", ["gwas"],
                   [*_COMMON, "predixcan_model", "predixcan_covariance"]),
    "smultixcan": ("S-PrediXcan by tissue followed by S-MultiXcan", ["gwas"],
                   [*_COMMON, "multixcan_models", "multixcan_covariance"]),
}
TOOLS = {"fusion": "Rscript", "spredixcan": "metaxcan_python", "smultixcan": "metaxcan_python"}
RESOURCES = {
    "fusion_weights": "FUSION .pos index with WGT paths relative to the index directory",
    "predixcan_model": "Tissue-specific PredictDB SQLite model",
    "predixcan_covariance": "SNP covariance matching the PredictDB model and SNP key",
    "multixcan_models": "Model and covariance manifest for at least two tissues",
    "multixcan_covariance": "Cross-tissue SNP covariance matched to the model release",
}
SUFFIXES = {}
INTENTS = {
    "fusion": r"(?<![a-z])fusion(?![a-z])",
    "spredixcan": r"s[ _-]?predixcan",
    "smultixcan": r"s[ _-]?multixcan",
}


def _relative_file(folder, name):
    path = (folder / name).resolve()
    if (not re.fullmatch(r"[\w./-]+", name) or Path(name).is_absolute()
            or path != folder / name or not path.is_relative_to(folder)
            or not path.is_file() or not path.stat().st_size):
        raise ValueError("Missing or unsafe relative file in TWAS index")
    return path


def _fusion_index(index, chrom):
    data = pd.read_csv(index, sep=r"\s+", dtype=str, keep_default_na=False)
    if not {"WGT", "ID", "CHR", "P0", "P1"} <= set(data):
        raise ValueError("FUSION index requires WGT ID CHR P0 P1")
    data = data[data.CHR == str(chrom)]
    if (data.empty or data.WGT.duplicated().any()
            or not data.ID.str.fullmatch(r"[\w.:+-]+").all()
            or not data.P0.str.isdecimal().all() or not data.P1.str.isdecimal().all()):
        raise ValueError("Invalid FUSION index or no weights on fusion_chrom")
    # Export just the columns read in association mode, without R comment/quote syntax.
    return data[["WGT", "ID", "CHR", "P0", "P1"]]


def _panels(index):
    from .analysis import read_table

    table = read_table(index)
    if list(table) != ["model", "covariance"] or len(table) < 2:
        raise ValueError("Supply model and covariance columns for at least two tissues")
    pairs = [(_relative_file(index.parent, model), _relative_file(index.parent, cov))
             for model, cov in table.itertuples(index=False, name=None)]
    if (len({db.parent for db, _ in pairs}) != 1
            or len({db.name.casefold() for db, _ in pairs}) != len(pairs)
            or any(not re.fullmatch(r"[\w.-]+\.db", db.name) for db, _ in pairs)):
        raise ValueError("Use distinct tissue .db files from one model directory")
    return pairs


def _model(db, snp_key):
    with closing(sqlite3.connect(db.as_uri() + "?mode=ro&immutable=1", uri=True)) as conn:
        conn.execute("PRAGMA trusted_schema=OFF")
        columns = {row[1] for row in conn.execute("PRAGMA table_info(weights)")}
        if not {snp_key, "gene", "weight", "ref_allele", "eff_allele"} <= columns:
            raise ValueError("PredictDB weights table does not match metaxcan_snp_key")


def _covariance(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf8") as stream:
        if (stream.readline().split() != ["GENE", "RSID1", "RSID2", "VALUE"]
                or not stream.readline().strip()):
            raise ValueError("Expected nonempty MetaXcan GENE RSID1 RSID2 VALUE covariance")


def check(root, study, steps, paths, binaries, errors):
    if not TASKS.keys() & set(steps):
        return
    if (study.build != study.twas_build or study.build != study.ld_build
            or study.ancestry != study.ld_ancestry):
        errors.append("TWAS requires matching GWAS, model and LD builds and matching LD ancestry")
    scripts = []
    if "fusion" in steps:
        scripts.append("fusion")
        if study.fusion_chrom and "bfile.bed" in paths:
            suffix = re.search(r"\d+$", paths["bfile.bed"].stem)
            if not suffix or suffix.group() != str(study.fusion_chrom):
                errors.append("FUSION bfile prefix must end in the unpadded chromosome number")
    if {"spredixcan", "smultixcan"}.intersection(steps):
        scripts.append("spredixcan")
        if "smultixcan" in steps:
            scripts.append("smultixcan")
        # Keep the venv launcher rather than dereferencing its interpreter symlink.
        python = shutil.which(os.getenv("HGA_METAXCAN_PYTHON", ""))
        if not python:
            errors.append("Set HGA_METAXCAN_PYTHON to the MetaXcan Python interpreter")
        else:
            binaries["metaxcan_python"] = str(Path(python).absolute())
        if (study.metaxcan_h2 is None) != (study.metaxcan_n is None):
            errors.append("Supply both metaxcan_h2 and metaxcan_n or neither")
    for tool in scripts:
        name = f"HGA_{tool.upper()}_SCRIPT"
        path = Path(os.getenv(name, ""))
        if not path.is_file() or not path.stat().st_size:
            errors.append(f"Set {name} to the installed script")
            continue
        binaries[tool + "_script"] = str(path.resolve())
        if tool == "fusion":
            helper = path.resolve().parent / "utils" / "plink_utils.R"
            if helper.is_file():
                binaries["fusion_plink_utils"] = str(helper)
    try:
        if "fusion" in steps and "fusion_weights" in paths and study.fusion_chrom:
            index = paths["fusion_weights"]
            for i, wgt in enumerate(_fusion_index(index, study.fusion_chrom).WGT):
                paths[f"fusion_wgt_{i}"] = _relative_file(index.parent, wgt)
        if "spredixcan" in steps and "predixcan_model" in paths:
            _model(paths["predixcan_model"], study.metaxcan_snp_key)
        if "smultixcan" in steps and "multixcan_models" in paths:
            for i, (db, cov) in enumerate(_panels(paths["multixcan_models"])):
                paths[f"multi_db_{i}"], paths[f"multi_cov_{i}"] = db, cov
                _model(db, study.metaxcan_snp_key)
                _covariance(cov)
        for task, field in (("spredixcan", "predixcan_covariance"),
                            ("smultixcan", "multixcan_covariance")):
            if task in steps and field in paths:
                _covariance(paths[field])
    except (ValueError, OSError, EOFError, sqlite3.Error) as exc:
        errors.append(f"Check TWAS reference files. {exc}")


def _results(path, task):
    fusion = task == "fusion"
    table = pd.read_csv(path, sep="," if task == "spredixcan" else "\t", dtype=str,
                        keep_default_na=False)
    gene, p, z = ("ID", "TWAS.P", "TWAS.Z") if fusion else ("gene", "pvalue", "zscore")
    if not {gene, p} <= set(table):
        raise ValueError(f"Missing {task} result columns")
    raw = table[p].str.strip()
    values = raw.mask(raw.isin(["", "NA"])).astype(float)
    tested = values.notna()
    if (not values[tested].between(0, 1).all()
            or table.loc[tested, gene].str.strip().isin(["", "NA"]).any()):
        raise ValueError(f"Invalid {task} identifier or P value")
    if task == "smultixcan":
        if not {"n", "n_indep", "status"} <= set(table):
            raise ValueError("Missing S-MultiXcan diagnostics")
        tested &= table.status == "0"
        n, k = (table.loc[tested, c].astype(float) for c in ["n", "n_indep"])
        if not ((k >= 1) & (k <= n) & np.isfinite(n)).all():
            raise ValueError("Invalid S-MultiXcan effective model count")
    elif z not in table or not np.isfinite(table.loc[tested, z].astype(float)).all():
        raise ValueError(f"Invalid {task} Z score")
    if not tested.any() and not fusion:
        raise ValueError(f"No valid {task} tests")
    return {"tested": int(tested.sum()), "skipped_rows": int((~tested).sum()),
            "min_p": float(values[tested].min()) if tested.any() else None}


def _fusion(paths, study, binaries, out, commands, stats, input_file):
    from .backends import check_plink, execute

    result = check_plink(paths, "fusion", stats)
    index = paths["fusion_weights"]
    chrom = str(study.fusion_chrom)
    weights = _fusion_index(index, chrom)
    for i, wgt in enumerate(weights.WGT):
        if paths.get(f"fusion_wgt_{i}") != _relative_file(index.parent, wgt):
            raise ValueError("FUSION index changed after planning")
    weights.to_csv(out / "fusion.pos", sep="\t", index=False)
    # FUSION locates its R helpers relative to its install tree via here().
    script = json.dumps(Path(binaries["fusion_script"]).as_posix(), ensure_ascii=False)
    (out / "fusion_run.R").write_text(
        f"script <- {script}\nsetwd(dirname(script))\nsource(script)\n", encoding="utf8"
    )
    args = [binaries["Rscript"], "--vanilla", "fusion_run.R", "--sumstats", str(input_file),
            "--weights", str(out / "fusion.pos"), "--weights_dir", str(index.parent),
            "--ref_ld_chr", str(paths["bfile.bed"].with_suffix("")).removesuffix(chrom),
            "--chr", chrom, "--out", str(out / "fusion.tsv")]
    if study.fusion_model:
        args.extend(["--force_model", study.fusion_model])
    execute(args, out, "fusion", commands)
    result.update(_results(out / "fusion.tsv", "fusion"))
    mhc = out / "fusion.tsv.MHC"
    result["mhc_tested"] = _results(mhc, "fusion")["tested"] if mhc.exists() else 0
    if result["tested"] + result["mhc_tested"] == 0:
        raise ValueError("No valid FUSION tests")
    result["weights"] = len(weights)
    return result


def _metaxcan(task, paths, study, binaries, out, commands, input_file):
    from .backends import execute

    common = ["--gwas_file", str(input_file), "--snp_column", "SNP",
              "--effect_allele_column", "A1", "--non_effect_allele_column", "A2",
              "--zscore_column", "Z", "--model_db_snp_key", study.metaxcan_snp_key,
              "--keep_non_rsid", "--throw"]
    python = binaries["metaxcan_python"]

    def single(db, cov, output, label):
        args = [python, binaries["spredixcan_script"], *common, "--model_db_path", str(db),
                "--covariance", str(cov), "--output_file", str(output)]
        if study.metaxcan_h2 is not None:
            args += ["--gwas_h2", str(study.metaxcan_h2), "--gwas_N", str(study.metaxcan_n)]
        execute(args, out, label, commands)
        return _results(output, "spredixcan")

    if task == "spredixcan":
        return single(paths["predixcan_model"], paths["predixcan_covariance"],
                      out / "spredixcan.csv", "spredixcan")
    folder = out / "tissues"
    folder.mkdir()
    models = []
    for i in range(sum(key.startswith("multi_db_") for key in paths)):
        db = paths[f"multi_db_{i}"]
        single(db, paths[f"multi_cov_{i}"], folder / (db.stem + ".csv"), f"tissue_{i}")
        models.append(db)
    # Only allow models inventoried by check(), even if their directory contains other .db files.
    pattern = "^(?:" + "|".join(re.escape(db.name) for db in models) + ")$"
    output = out / "smultixcan.tsv"
    args = [python, binaries["smultixcan_script"], *common,
            "--models_folder", str(models[0].parent), "--models_name_filter", pattern,
            "--models_name_pattern", r"^(.+)\.db$", "--metaxcan_folder", str(folder),
            "--metaxcan_file_name_parse_pattern", r"^(.+)\.csv$",
            "--snp_covariance", str(paths["multixcan_covariance"]),
            "--cutoff_condition_number", str(study.multixcan_condition), "--output", str(output)]
    execute(args, out, "smultixcan", commands)
    return {**_results(output, task), "tissues": len(models)}


def run(task, paths, study, binaries, out, commands):
    stats = pd.read_csv(out / "gwas.tsv", sep="\t", dtype={"SNP": str}, keep_default_na=False)
    if task == "fusion":
        stats = stats[stats.CHR == study.fusion_chrom]
    pal = (stats.EA + stats.NEA).isin(["AT", "TA", "CG", "GC"])
    stats = stats[~pal]
    z = stats.BETA / stats.SE
    if stats.empty or not np.isfinite(z).all() or not stats.SNP.str.fullmatch(r"[\w.:+-]+").all():
        raise ValueError("Expected non-palindromic TWAS markers with valid IDs and finite signed Z")
    input_file = out / f"{task}.sumstats.tsv"
    stats[["SNP", "EA", "NEA"]].assign(Z=z).to_csv(
        input_file, sep="\t", header=["SNP", "A1", "A2", "Z"], index=False
    )
    if task == "fusion":
        result = _fusion(paths, study, binaries, out, commands, stats, input_file)
    else:
        result = _metaxcan(task, paths, study, binaries, out, commands, input_file)
        result["calibration_requested"] = study.metaxcan_h2 is not None
    return {**result, "gwas_markers": len(stats), "palindromic_removed": int(pal.sum())}
