"""HGA-Bench pilot. Data are fetched on demand. Only summary checks are published."""

import gzip
import json
from pathlib import Path
from uuid import uuid4

import numpy as np
import pandas as pd

from . import __version__
from .analysis import align, cis_qtl
from .backends import execute
from .benchmark_reference import replay_molecular
from .engine import digest, run, verify
from .fetch import public_inputs
from .formats import plink_dosage
from .plan import Study, executable

GENE = "ENSG00000168461.12"
TSS = 9708165
WINDOW = 50000
PREFIX = "GEUVADIS.445_samples."


def plink_summary(path):
    raw = pd.read_csv(path, sep="\t", dtype={"ID": str}, keep_default_na=False)
    if not raw.TEST.eq("ADD").all() or raw.ID.duplicated().any() or not raw.ERRCODE.eq(".").all():
        raise ValueError("Non-additive, duplicate or failed PLINK2 estimates")
    mapped = raw.rename(
        columns={
            "#CHROM": "CHR",
            "ID": "SNP",
            "A1": "EA",
            "OMITTED": "NEA",
            "A1_FREQ": "EAF",
            "OBS_CT": "N",
        }
    )
    return mapped[["SNP", "CHR", "POS", "EA", "NEA", "EAF", "BETA", "SE", "P", "N"]]


def prepare_geuvadis(cache, data, commands):
    plink, plink2 = executable("plink"), executable("plink2")
    if not plink or not plink2:
        raise ValueError("Install PLINK 1.9 and PLINK 2 or use hga fetch-tools")
    base = cache / (PREFIX + "GRCh38.20170504.maf01.filtered.nodup.chr18")
    execute(
        [
            plink2,
            "--pfile",
            str(base),
            "--chr",
            "18",
            "--from-bp",
            str(TSS - WINDOW),
            "--to-bp",
            str(TSS + WINDOW),
            "--snps-only",
            "just-acgt",
            "--max-alleles",
            "2",
            "--maf",
            "0.05",
            "--geno",
            "0",
            "--make-bed",
            "--out",
            "region",
        ],
        data,
        "make-bed",
        commands,
    )
    execute(
        [
            plink,
            "--bfile",
            "region",
            "--recode",
            "A-transpose",
            "--keep-allele-order",
            "--out",
            "genotypes",
        ],
        data,
        "export",
        commands,
    )
    plink_dosage(data / "region", data / "genotypes.traw", data / "matrix.tsv")
    geno = pd.read_csv(data / "matrix.tsv", sep="\t")
    samples = geno.columns[5:].tolist()
    if len(samples) != 445 or len(geno) != 368:
        raise ValueError("Unexpected public cohort dimensions. Verify PLINK and input versions.")
    cov = pd.read_csv(cache / (PREFIX + "covariates.txt"), sep="\t", index_col=0).T
    with gzip.open(cache / (PREFIX + "expression.bed.gz"), "rt") as source:
        header = source.readline().strip().split("\t")
        row = next(
            (
                line.strip().split("\t")
                for line in source
                if line.startswith(f"chr18\t{TSS - 1}\t{TSS}\t{GENE}\t")
            ),
            None,
        )
    if (
        row is None
        or len(row) != len(header)
        or set(header[4:]) != set(samples)
        or set(cov.index) != set(samples)
    ):
        raise ValueError("GEUVADIS feature or IID mismatch")
    expression = pd.Series(row, index=header)[samples].astype(float)
    # Fixed interleaved split in released sample order. The reference contains both arms.
    discovery, outcome = samples[::2], samples[1::2]
    for label, ids in [("A", discovery), ("B", outcome)]:
        cov.loc[ids].rename(columns={"sex": "sex_cov"}).to_csv(
            data / f"{label}.cov", sep="\t", index_label="#IID"
        )
        expression.loc[ids].rename("expression").to_csv(
            data / f"{label}.pheno", sep="\t", index_label="#IID"
        )
        execute(
            [
                plink2,
                "--bfile",
                "region",
                "--pheno",
                label + ".pheno",
                "--covar",
                label + ".cov",
                "--covar-variance-standardize",
                "--glm",
                "hide-covar",
                "omit-ref",
                "cols=+a1freq",
                "--out",
                label,
            ],
            data,
            label + "-regression",
            commands,
        )
    plink_summary(data / "B.expression.glm.linear").to_csv(
        data / "outcome.tsv", sep="\t", index=False
    )
    geno[[*geno.columns[:5], *discovery]].to_csv(data / "dosage.tsv", sep="\t", index=False)
    cov.loc[discovery].to_csv(data / "covariates.tsv", sep="\t", index_label="IID")
    traits = expression.loc[discovery[::-1]].to_frame().T
    traits.insert(0, "TSS", TSS)
    traits.insert(0, "CHR", 18)
    traits.insert(0, "FEATURE", GENE)
    traits.to_csv(data / "traits.tsv", sep="\t", index=False)
    return float(expression.loc[outcome].std())


def crosscheck(data, directory):
    ref = plink_summary(data / "A.expression.glm.linear")
    est = pd.read_csv(directory / "cis.tsv", sep="\t")
    both = est.merge(
        ref,
        on=["SNP", "CHR", "POS", "EA", "NEA", "N"],
        suffixes=("_HGA", "_PLINK"),
        validate="one_to_one",
    )
    if len(both) != len(ref) or len(both) != len(est):
        raise ValueError("Incomplete matched reference panel")
    deltas = pd.DataFrame(
        {
            "SNP": both.SNP,
            "abs_beta": abs(both.BETA_HGA - both.BETA_PLINK),
            "abs_se": abs(both.SE_HGA - both.SE_PLINK),
            "abs_log10_p": abs(np.log10(both.P_HGA) - np.log10(both.P_PLINK)),
        }
    )
    deltas.to_csv(data / "comparison.tsv", sep="\t", index=False)
    return deltas


def paired_controls(data, directory, record):
    """Paired invariance and rejection checks on a copy of the public study."""
    controls = data / "controls"
    controls.mkdir()
    geno = pd.read_csv(data / "dosage.tsv", sep="\t")
    baseline = pd.read_csv(directory / "alignment.tsv", sep="\t")
    eligible = baseline[baseline.STATUS == "same"].set_index("SNP")
    mask = geno.SNP.isin(eligible.index)
    geno.loc[mask, ["EA", "NEA"]] = geno.loc[mask, ["NEA", "EA"]].to_numpy()
    geno.loc[mask, geno.columns[5:]] = 2 - geno.loc[mask, geno.columns[5:]]
    geno.to_csv(controls / "reversed.tsv", sep="\t", index=False)
    paths = {
        "dosage": controls / "reversed.tsv",
        "traits": data / "traits.tsv",
        "covariates": data / "covariates.tsv",
    }
    scan, _ = cis_qtl(paths, WINDOW, controls)
    summary = pd.read_csv(directory / "gwas.tsv", sep="\t")
    flipped = align(summary, scan, controls)
    after = pd.read_csv(controls / "alignment.tsv", sep="\t").set_index("SNP").loc[eligible.index]
    record("allele_swaps_detected", flipped.get("swap", 0), len(eligible))
    record(
        "oriented_beta_max_drift",
        float(abs(after.QTL_BETA_ON_GWAS_EA - eligible.QTL_BETA_ON_GWAS_EA).max()),
        1e-10,
        "le",
    )
    cov = pd.read_csv(paths["covariates"], sep="\t")
    cov.loc[0, "IID"] = "unmatched-donor"
    paths["covariates"] = controls / "mismatch.tsv"
    cov.to_csv(paths["covariates"], sep="\t", index=False)
    rejected = False
    try:
        cis_qtl(paths, WINDOW, controls)
    except ValueError as exc:
        if "sample IDs" not in str(exc):
            raise
        rejected = True
    record("donor_mismatch_rejected", rejected, True)


def benchmark(root: Path, suite: str):
    root = root.resolve()
    tag = "bench-" + uuid4().hex[:10]
    data = root / "benchmarks" / tag
    data.mkdir(parents=True)
    (root / "studies").mkdir(exist_ok=True)
    inputs = []
    checks = []
    runs = []
    commands = []

    def record(name, value, limit, op="eq"):
        passed = value == limit if op == "eq" else value <= limit
        checks.append(
            {"check": name, "observed": value, "rule": op, "threshold": limit, "pass": bool(passed)}
        )

    def evaluate(label, study):
        name = f"{tag}-{label}"
        (root / "studies" / (name + ".json")).write_text(
            study.model_dump_json(indent=2), encoding="utf-8"
        )
        result = run(root, name)
        runs.append(result["run_id"])
        record(label + "_integrity", verify(root, result["run_id"])["verified"], True)
        return result

    try:
        inputs = public_inputs(root, suite)
        if suite in {"geuvadis", "geuvadis-full", "full"}:
            sd = prepare_geuvadis(root / "bench-cache", data, commands)
            tasks = ["convert"]
            if suite in {"geuvadis-full", "full"}:
                tasks.extend(["tensorqtl", "cojo", "sbayesr", "smr", "coloc"])
            prefix = data.relative_to(root).as_posix() + "/"
            study = Study(
                build="GRCh38",
                qtl_build="GRCh38",
                ld_build="GRCh38",
                tasks=tasks,
                summary=prefix + "outcome.tsv",
                traits=prefix + "traits.tsv",
                dosage=prefix + "dosage.tsv",
                covariates=prefix + "covariates.tsv",
                bfile=prefix + "region",
                window_bp=WINDOW,
                ancestry="GEUVADIS-mixed",
                ld_ancestry="GEUVADIS-mixed",
                outcome_type="quant",
                outcome_sd=sd,
                chain_length=1000,
                burn_in=200,
                seed=17,
            )
            result = evaluate("geuvadis", study)
            directory = root / "runs" / result["run_id"]
            errors = crosscheck(data, directory)
            record("aligned_PLINK2_pairs", len(errors), 368)
            for field, tol in [("abs_beta", 1e-6), ("abs_se", 1e-6), ("abs_log10_p", 1e-5)]:
                record("maximum_" + field, float(errors[field].max()), tol, "le")
            record("palindromic_exclusions", result["metrics"]["align"].get("palindromic", 0), 50)
            record("SMR_coloc_pairs", result["metrics"]["convert"]["exported_pairs"], 318)
            paired_controls(data, directory, record)
            if suite in {"geuvadis-full", "full"}:
                metrics = result["metrics"]
                record("tensorQTL_concordant", metrics["tensorqtl"]["concordant"], 368)
                record("COJO_nonempty", metrics["cojo"]["output_rows"] > 0, True)
                record("SMR_HEIDI_available", metrics["smr"]["heidi_tests"], 1)
                record("coloc_posterior_available", metrics["coloc"]["features"], 1)
                abf_drift, smr_p_relative = replay_molecular(directory, sd)
                record("coloc_independent_max_posterior_drift", abf_drift, 1e-10, "le")
                record("SMR_independent_relative_p_drift", smr_p_relative, 3e-4, "le")
                record("SBayesR_rows", metrics["sbayesr"]["output_rows"], 368)
                record("SBayesR_nonzero", metrics["sbayesr"]["nonzero_effects"] > 0, True)
        if suite in {"pbmc", "full"}:
            result = evaluate(
                "pbmc", Study(tasks=["single_cell"], h5ad="bench-cache/pbmc3k_raw.h5ad")
            )
            metrics = result["metrics"]["single_cell"]
            for field, expected in [("cells", 2700), ("features", 32738), ("counts", 6390631)]:
                record("PBMC_" + field, metrics[field], expected)
    except Exception as exc:
        record("execution", False, True)
        (data / "failure.txt").write_text(str(exc), encoding="utf-8")
        raise
    finally:
        public = {
            "id": tag,
            "suite": suite,
            "version": __version__,
            "runs": runs,
            "passed": sum(c["pass"] for c in checks),
            "total": len(checks),
            "report": (data / "report.md").relative_to(root).as_posix(),
        }
        provenance = {
            **public,
            "sources": inputs,
            "checks": checks,
            "preparation": commands,
            "preprocessors": {p["argv"][0]: digest(p["argv"][0]) for p in commands},
        }
        (data / "benchmark.json").write_text(json.dumps(provenance, indent=2), encoding="utf-8")
        pd.DataFrame(checks).to_csv(data / "checks.tsv", sep="\t", index=False)
        lines = [
            "# HGA-Bench · development pilot",
            "",
            f"{public['passed']} / {len(checks)} checks passed · {suite} · {tag}",
            "",
            "| Check | Observed | Rule | Pass |",
            "|---|---:|---|---|",
        ]
        for c in checks:
            lines.append(
                f"| {c['check']} | {c['observed']} | {c['rule']} {c['threshold']} | {c['pass']} |"
            )
        lines.extend(["", "## Scope", ""])
        if suite != "pbmc":
            lines.extend(
                [
                    f"GEUVADIS · {GENE} · chr18 · TSS ±50 kb. Two disjoint arms (223 / 222 donors) of the same expression phenotype, 26 covariates and a shared 445-person LD reference. Selected after an exploratory screen.",
                    "PLINK 2 and HGA use the same variants. Discovery trait columns are reversed to exercise IID alignment. P uses a finite-sample t reference. Normal Wald scores may differ.",
                    "",
                ]
            )
        if suite in {"geuvadis-full", "full"}:
            lines.extend(
                [
                    "COJO and GCTB are execution checks. SMR delta-method and coloc ABF posteriors are independently recalculated. HEIDI is an execution check. The short chain and selected locus cannot validate convergence, clinical prediction, mediation or disease causality.",
                    "",
                ]
            )
        if suite in {"pbmc", "full"}:
            lines.extend(
                [
                    "PBMC3k is a single-donor count matrix. Only matrix dimensions and total counts are evaluated.",
                    "",
                ]
            )
        lines.extend([f"- [Run {r}](../../runs/{r}/report.md)" for r in runs])
        lines.append("- [Checks and sources](benchmark.json)")
        (data / "report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    return public
