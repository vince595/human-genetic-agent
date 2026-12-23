"""Narrow, shell-free adapters. All runs write into a fresh directory."""

import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from .formats import plink_dosage
from .plan import TOOLS


def command_lines(task, study, paths, binary):
    prefix = [binary]
    if task == "plink":
        return [
            prefix
            + [
                "--bfile",
                str(paths["bfile.bed"].with_suffix("")),
                "--keep-allele-order",
                "--recode",
                "A-transpose",
                "--out",
                "plink",
            ]
        ]
    if task == "coloc":
        return [
            prefix
            + [
                "--vanilla",
                str(Path(__file__).with_name("coloc.R")),
                study.outcome_type,
                str(study.outcome_sd or 1),
            ]
        ]
    if task == "smr":
        return [
            prefix + ["--qfile", "qtl.query.tsv", "--make-besd", "--out", "molecular"],
            prefix
            + [
                "--bfile",
                str(paths["bfile.bed"].with_suffix("")),
                "--gwas-summary",
                "gwas.ma",
                "--beqtl-summary",
                "molecular",
                "--peqtl-smr",
                "5e-8",
                "--out",
                "smr",
            ],
        ]
    if task == "gwaslab":
        if Path(binary).samefile(sys.executable):
            prefix += ["-m", "gwaslab_agent"]
        build = "19" if study.build == "GRCh37" else "38"
        return [
            prefix
            + [
                "io",
                "load",
                "--path",
                "lab-input.tsv",
                "--fmt",
                "gwaslab",
                "--build",
                build,
                "--out",
                "raw.gsf",
            ],
            prefix + ["qc", "basic-check", "--in", "raw.gsf", "--remove", "--out", "checked.gsf"],
            prefix + ["ops", "get-lead", "--in", "checked.gsf", "--out", "leads.tsv"],
        ]
    if task == "clawbio":
        return [prefix + ["run", "gwas", "--rsid", study.rsid, "--output", "lookup"]]
    if task == "sbayesr":
        prepare = []
        if "ldm.bin" in paths:
            ld = str(paths["ldm.bin"].with_suffix(""))
        else:
            ld = "reference.ldm.full"
            prepare = [
                prefix
                + [
                    "--bfile",
                    str(paths["bfile.bed"].with_suffix("")),
                    "--make-full-ldm",
                    "--out",
                    "reference",
                ]
            ]
        return prepare + [
            prefix
            + [
                "--sbayes",
                "R",
                "--ldm",
                ld,
                "--gwas-summary",
                "gwas.ma",
                "--chain-length",
                str(study.chain_length),
                "--burn-in",
                str(study.burn_in),
                "--seed",
                str(study.seed),
                "--out",
                "sbayesr",
            ]
        ]
    if task == "greml":
        args = ["--grm", "cohort", "--pheno", str(paths["pheno"]), "--reml"]
        if "qcovar" in paths:
            args += ["--qcovar", str(paths["qcovar"])]
        return [prefix + args + ["--out", "greml"]]
    args = ["--bfile", str(paths["bfile.bed"].with_suffix(""))]
    if task == "grm":
        return [prefix + args + ["--make-grm", "--out", "cohort"]]
    if task == "cojo":
        args += ["--cojo-file", "gwas.ma", "--cojo-collinear", str(study.cojo_collinear)]
        if study.cojo_mode == "select":
            args += ["--cojo-slct", "--cojo-p", str(study.cojo_p)]
        elif study.cojo_mode == "joint":
            args += ["--cojo-joint"]
            if "cojo_snps" in paths:
                args += ["--extract", str(paths["cojo_snps"])]
        else:
            args += ["--cojo-cond", str(paths["cojo_snps"])]
        return [prefix + args + ["--out", "cojo"]]
    raise ValueError("Unknown external analysis")


def _cojo_ids(paths):
    if "cojo_snps" not in paths:
        return set()
    ids = paths["cojo_snps"].read_text(encoding="utf8").splitlines()
    if (not ids or len(set(ids)) != len(ids)
            or any(len(s.split()) != 1 or s.strip() != s or s.startswith("\ufeff") for s in ids)):
        raise ValueError("cojo_snps requires one unique, unquoted SNP ID per line and no header")
    return set(ids)


def check_plink(paths, task, summary):
    def read(key):
        return pd.read_csv(paths[key], sep=r"\s+", header=None, dtype=str, keep_default_na=False)

    fam, bim = read("bfile.fam"), read("bfile.bim")
    if fam.shape[1] != 6 or bim.shape[1] != 6 or fam.duplicated([0, 1]).any():
        raise ValueError("Invalid PLINK FAM or BIM, or duplicate FID/IID")
    bed = paths["bfile.bed"]
    with bed.open("rb") as handle:
        if handle.read(3) != b"\x6c\x1b\x01" or bed.stat().st_size != 3 + len(bim) * (
            (len(fam) + 3) // 4
        ):
            raise ValueError("BED header or dimensions do not match BIM/FAM")
    stats = {"reference_samples": len(fam), "reference_snps": len(bim)}
    if task == "grm":
        for key in ("pheno", "qcovar"):
            if key in paths:
                data = read(key)
                if (
                    data.shape[1] < 3
                    or (key == "pheno" and data.shape[1] != 3)
                    or data.duplicated([0, 1]).any()
                    or len(data) != len(fam)
                    or len(data.merge(fam[[0, 1]], on=[0, 1])) != len(fam)
                ):
                    raise ValueError(f"Mismatched FID/IID or columns in {key}")
                values = data.iloc[:, 2:].to_numpy(float)
                if not np.isfinite(values).all() or (values == -9).any():
                    raise ValueError(f"Missing entries in {key}")
        return stats
    bim.columns = ["chr", "SNP", "cm", "pos", "a1", "a2"]
    bim["bed_index"] = np.arange(len(bim))
    common = summary.merge(bim, on="SNP", validate="one_to_one")
    if common.empty:
        raise ValueError("No common SNP IDs in GWAS and LD reference")
    if task == "cojo" and "cojo_snps" in paths:
        ids = _cojo_ids(paths)
        if int(common.SNP.isin(ids).sum()) != len(ids):
            raise ValueError("Every cojo_snps ID must be present in both GWAS and LD reference")
        stats["specified_snps"] = len(ids)
    coords = (common.CHR == common.chr.astype(int)) & (common.POS == common.pos.astype(int))
    same = (common.EA == common.a1) & (common.NEA == common.a2)
    swap = (common.EA == common.a2) & (common.NEA == common.a1)
    if not (coords & (same | swap)).all():
        raise ValueError("Coordinate or allele conflict in overlapping LD SNPs")
    # Count A1 per nonmissing diploid call in PLINK SNP-major BED, in bounded batches.
    n = len(fam)
    data = np.memmap(bed, mode="r", offset=3, dtype="uint8", shape=(len(bim), (n + 3) // 4))
    counts = np.array([2.0, np.nan, 1.0, 0.0])
    max_gap = 0.0
    batch = max(1, 1_000_000 // n)
    for start in range(0, len(common), batch):
        group = common.iloc[start : start + batch]
        packed = data[group.bed_index.to_numpy()]
        codes = (packed[:, :, None] >> np.array([0, 2, 4, 6], dtype=np.uint8)) & 3
        calls = counts[codes.reshape(len(group), -1)[:, :n]]
        if np.isnan(calls).all(axis=1).any():
            raise ValueError("An LD marker has no called genotypes")
        freq = np.nanmean(calls, axis=1) / 2
        expected = np.where(group.EA == group.a1, freq, 1 - freq)
        max_gap = max(max_gap, float(abs(expected - group.EAF.to_numpy()).max()))
    if max_gap > 0.20:
        raise ValueError("Maximum GWAS and BIM-oriented reference EAF gap exceeds 0.20")
    return dict(stats, common_snps=len(common), matching_order=int(same.sum()), max_eaf_gap=max_gap)


EXPECTED = {
    "plink": ["plink.traw"],
    "smr": ["molecular.esi", "molecular.epi", "molecular.besd", "smr.smr"],
    "coloc": ["coloc.tsv"],
    "gwaslab": ["checked.gsf", "leads.tsv"],
    "grm": ["cohort.grm.bin", "cohort.grm.N.bin", "cohort.grm.id"],
    "greml": ["greml.hsq"],
    "sbayesr": ["sbayesr.snpRes"],
    "clawbio": ["lookup/report.md", "lookup/result.json", "lookup/raw_results.json"],
}


def _cojo_results(study, paths, summary, out, result):
    conditional = study.cojo_mode == "conditional"
    path = out / ("cojo.cma.cojo" if conditional else "cojo.jma.cojo")
    if study.cojo_mode == "select" and not path.exists():
        log = out / "cojo-1.log"
        if log.is_file() and "No SNPs have been selected." in log.read_text(errors="replace"):
            return {"output_rows": 0, "tested": 0, "min_p": None}
    if not path.is_file() or not path.stat().st_size:
        raise RuntimeError(f"Missing {path.name}. Review the COJO log")
    ids = _cojo_ids(paths)
    table = pd.read_csv(path, sep=r"\s+", dtype=str, keep_default_na=False)
    if table.empty or table.SNP.duplicated().any() or not table.SNP.isin(summary.SNP).all():
        raise RuntimeError("Missing, duplicate or unexpected COJO marker IDs")
    if conditional:
        given = pd.read_csv(out / "cojo.given.cojo", sep=r"\s+", dtype=str, keep_default_na=False)
        if len(given) != len(ids) or set(given.SNP) != ids or table.SNP.isin(ids).any():
            raise RuntimeError("GCTA did not condition on the requested SNP set")
    elif study.cojo_mode == "joint" and (
        (ids and set(table.SNP) != ids) or (not ids and len(table) != result["common_snps"])
    ):
        raise RuntimeError("GCTA did not fit all requested SNPs jointly")
    fields = ["bC", "bC_se", "pC"] if conditional else ["bJ", "bJ_se", "pJ"]
    # GCTA reports NA in all three conditional columns for collinear SNPs.
    missing = (table[fields] == "NA").all(axis=1) & conditional
    values = table.loc[~missing, fields].to_numpy(dtype=float)
    if (not len(values) or not np.isfinite(values).all() or (values[:, 1] <= 0).any()
            or (values[:, 2] < 0).any() or (values[:, 2] > 1).any()):
        raise RuntimeError("No estimable tests or invalid COJO statistics")
    return {"output_rows": len(table), "tested": len(values), "unestimated": int(missing.sum()),
            "min_p": float(values[:, 2].min())}


def execute(command, out, label, commands, *, tool=None):
    from .native import native_env
    logfile = out / f"{label}.log"
    commands.append({"argv": command, "log": logfile.name})
    with logfile.open("wb") as log:
        completed = subprocess.run(
            command,
            check=False,
            cwd=out,
            stdin=subprocess.DEVNULL,
            stdout=log,
            stderr=subprocess.STDOUT,
            timeout=86400,
            shell=False,
            env={**native_env(tool), "PYTHONUTF8": "1", "APPIMAGE_EXTRACT_AND_RUN": "1"},
        )
    commands[-1]["exit"] = completed.returncode
    if completed.returncode:
        raise RuntimeError(f"{label} exited with {completed.returncode}. See {logfile.name}")


def run_backend(task, study, paths, binaries, summary, out, commands):
    result = {}
    if task == "gwaslab":
        summary.rename(columns={"SNP": "SNPID"}).to_csv(
            out / "lab-input.tsv", sep="\t", index=False
        )
    if task in {"grm", "cojo", "smr"} or (task == "sbayesr" and not study.ldm):
        result.update(check_plink(paths, task, summary))
    if task == "cojo":
        result.update(mode=study.cojo_mode, collinear=study.cojo_collinear)
        if study.cojo_mode == "select":
            result["selection_p"] = study.cojo_p
        elif study.cojo_mode == "joint":
            if result.get("specified_snps", result["common_snps"]) >= result["reference_samples"]:
                raise ValueError("Joint COJO requires fewer SNPs than LD reference samples")
        elif result["specified_snps"] >= min(result["common_snps"], result["reference_samples"]):
            raise ValueError("Condition on fewer SNPs and leave at least one test marker")
    if (
        task == "sbayesr"
        and not study.ldm
        and (result["reference_snps"] > 5000 or summary.CHR.nunique() != 1)
    ):
        raise ValueError(
            "On-demand full LD is restricted to one region up to 5000 markers. Supply ldm."
        )
    for i, command in enumerate(command_lines(task, study, paths, binaries[TOOLS[task]])):
        execute(command, out, f"{task}-{i + 1}", commands)
    for filename in EXPECTED.get(task, []):
        output = out / filename
        if not output.is_file() or not output.stat().st_size:
            raise RuntimeError(
                f"{filename} missing or empty. Inspect tool logs for null results or errors."
            )
    if task == "clawbio":
        lookup = json.loads((out / "lookup/result.json").read_bytes())
        if lookup["summary"]["rsid"] != study.rsid or lookup.get("ok") is False:
            raise RuntimeError("ClawBio lookup failed or returned an unexpected rsID")
        sources = json.loads((out / "lookup/raw_results.json").read_bytes())["api_results"]
        status = {key: value.get("status") for key, value in sources.items()}
        ok = sum(value == "ok" for value in status.values())
        skipped = sum(value == "skipped" for value in status.values())
        if not ok:
            raise RuntimeError("No accessible ClawBio data sources")
        result.update(
            sources=len(status),
            source_errors=len(status) - ok - skipped,
            sources_ok=ok,
            sources_skipped=skipped,
        )
        for source, value in status.items():
            result[source] = value
        for category in ("gwas", "eqtls"):
            count = lookup["summary"]["total_" + category]
            result[category + "_records"] = count if count or ok == len(status) else None
    if task == "cojo":
        result.update(_cojo_results(study, paths, summary, out, result))
    if task in ("gwaslab", "sbayesr"):
        table = pd.read_csv(out / EXPECTED[task][-1], sep=r"\s+")
        result["output_rows"] = len(table)
        if task == "sbayesr" and (table.empty or not np.isfinite(table["A1Effect"]).all()):
            raise RuntimeError("Invalid SBayesR posterior effects")
        if task == "sbayesr":
            result["nonzero_effects"] = int(table.A1Effect.ne(0).sum())
            if not result["nonzero_effects"]:
                raise RuntimeError(
                    "All SBayesR posterior effects are zero. Inspect LD and convergence."
                )
            flagged = out / "sbayesr.skepticalSNPs"
            result["skeptical_file_nonempty"] = flagged.exists() and flagged.stat().st_size > 0
    if task == "plink":
        result = plink_dosage(
            paths["bfile.bed"].with_suffix(""), out / "plink.traw", out / "dosage.tsv"
        )
    if task == "coloc":
        table = pd.read_csv(out / "coloc.tsv", sep="\t")
        pp = table[[f"PP.H{i}.abf" for i in range(5)]].to_numpy(float)
        if not len(pp) or (pp < 0).any() or not np.allclose(pp.sum(axis=1), 1):
            raise RuntimeError("Invalid coloc posterior probabilities")
        result.update(features=len(table), max_pp_h4=float(pp[:, 4].max()))
    if task == "smr":
        table = pd.read_csv(out / "smr.smr", sep=r"\s+", dtype={"probeID": str, "topSNP": str})
        if table.empty or not table.p_SMR.between(0, 1).all():
            raise RuntimeError("No valid SMR tests. Check instrument strength and logs.")
        query = pd.read_csv(out / "qtl.query.tsv", sep="\t", dtype=str, keep_default_na=False)
        pairs = table.merge(
            query, left_on=["probeID", "topSNP"], right_on=["Probe", "SNP"], validate="many_to_one"
        )
        if len(pairs) != len(table):
            raise RuntimeError("SMR lead is missing from the harmonized query")
        result["lead_se_max_relative_change"] = float(
            abs(pairs.se_eQTL / pairs.se.astype(float) - 1).max()
        )
        result.update(
            probes=len(table),
            min_p_smr=float(table.p_SMR.min()),
            heidi_tests=int(table.p_HEIDI.between(0, 1).sum()),
        )
    if task == "greml":
        table = pd.read_csv(out / "greml.hsq", sep=r"\s+")
        h2 = table[table.iloc[:, 0] == "V(G)/Vp"]
        if len(h2) != 1 or not np.isfinite(h2.iloc[0, 1:3].to_numpy(float)).all():
            raise RuntimeError("GREML did not yield a finite heritability and SE")
        result.update(h2=float(h2.iloc[0, 1]), se=float(h2.iloc[0, 2]))
    return result
