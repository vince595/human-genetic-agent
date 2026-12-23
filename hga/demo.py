"""Generate fictional, deterministic data. No reference sequences or human records."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm


def write_plink(prefix, variants, samples, dosage):
    # PLINK1 SNP-major BED: 00 = A1/A1, 10 = het, 11 = A2/A2.
    codes = np.array([3, 2, 0], dtype=np.uint8)[dosage]
    codes = np.pad(codes, ((0, 0), (0, -len(samples) % 4)))
    packed = (codes.reshape(len(variants), -1, 4) << np.arange(0, 8, 2)).sum(axis=2)
    prefix.with_suffix(".bed").write_bytes(b"\x6c\x1b\x01" + packed.astype("uint8").tobytes())
    variants.assign(CM=0)[["CHR", "SNP", "CM", "POS", "EA", "NEA"]].to_csv(
        prefix.with_suffix(".bim"), sep="\t", index=False, header=False
    )
    pd.DataFrame({"FID": samples, "IID": samples, "PAT": 0, "MAT": 0, "SEX": 0, "Y": -9}).to_csv(
        prefix.with_suffix(".fam"), sep="\t", index=False, header=False
    )


def generate(root: Path):
    root = root.resolve()
    data = root / "demo-data"
    studies = root / "studies"
    if not studies.resolve().is_relative_to(root):
        raise ValueError("Studies directory outside workspace")
    studies.mkdir(parents=True, exist_ok=True)
    if any((studies / f"{name}.json").exists() for name in ["demo", "demo-gcta", "demo-gwaslab", "demo-meta"]):
        raise ValueError("Demo studies exist. Run 'hga run demo' or choose another workspace.")
    data.mkdir(exist_ok=False)
    rng = np.random.default_rng(712)
    n, m = 240, 1000
    samples = [f"S{i:03d}" for i in range(n)]
    variants = pd.DataFrame(
        {
            "SNP": [f"sim{i}" for i in range(m)],
            "CHR": np.repeat(np.arange(1, 6), m // 5),
            "POS": (np.arange(m) % 200 + 1) * 10000,
            "EA": "A",
            "NEA": "G",
        }
    )
    variants.loc[82, "NEA"] = "T"
    dosage = rng.binomial(2, rng.uniform(0.12, 0.48, (m, 1)), (m, n))
    write_plink(data / "cohort", variants, samples, dosage)
    eaf = dosage.mean(axis=1) / 2
    se = 1 / np.sqrt(2 * eaf * (1 - eaf) * 10000)
    z = rng.normal(size=m)
    z[[80, 340, 501, 863]] = [8, -6.6, 5.3, -7]
    variants.assign(EAF=eaf, BETA=z * se, SE=se, P=2 * norm.sf(abs(z)), N=10000).to_csv(
        data / "gwas.tsv", index=False, sep="\t"
    )
    # Deliberate swap of both allele labels AND coding for one variant.
    qtl = variants.copy()
    qtl.loc[80, ["EA", "NEA"]] = ["G", "A"]
    x = dosage.copy()
    x[80] = 2 - x[80]
    pd.concat([qtl, pd.DataFrame(x, columns=samples)], axis=1).to_csv(
        data / "dosage.tsv", sep="\t", index=False
    )
    cov = rng.normal(size=n)
    y = np.array([1.1 * dosage[80] + cov, -0.8 * dosage[340] + cov, cov]) + rng.normal(size=(3, n))
    meta = pd.DataFrame(
        {"FEATURE": ["geneA", "geneB", "geneC"], "CHR": [1, 2, 4], "TSS": [810000, 1410000, 510000]}
    )
    pd.concat([meta, pd.DataFrame(y, columns=samples)[samples[::-1]]], axis=1).to_csv(
        data / "traits.tsv", sep="\t", index=False
    )
    pd.DataFrame({"IID": samples, "PC1": cov}).to_csv(data / "cov.tsv", sep="\t", index=False)
    score = rng.normal(size=m) @ dosage
    pheno = (score - score.mean()) / score.std() + rng.normal(size=n) * 0.75
    pd.DataFrame({"FID": samples, "IID": samples, "Y": pheno}).to_csv(
        data / "phenotype.txt", sep="\t", header=False, index=False
    )
    base = {"synthetic": True, "build": "GRCh38", "summary": "demo-data/gwas.tsv"}
    # Independent synthetic estimates on the same variant grid. Deliberately reverse one allele pair.
    z2 = rng.normal(size=m)
    z2[[80, 340]] = [5, -4]
    cohort_b = variants.assign(EAF=eaf, BETA=z2 * se, SE=se, P=2 * norm.sf(abs(z2)), N=10000)
    cohort_b.loc[80, ["EA", "NEA", "EAF", "BETA"]] = ["G", "A", 1-eaf[80], -z2[80]*se[80]]
    cohort_b.to_csv(data / "cohort_b.tsv", sep="\t", index=False)
    configs = {
        "demo-meta": dict(
            synthetic=True, build="GRCh38", tasks=["meta_ivw", "meta_random", "gwas"], outcome_type="quant",
            meta_studies=["demo-data/gwas.tsv", "demo-data/cohort_b.tsv"],
            meta_overlap="independent", summary_from="meta_ivw",
        ),
        "demo": dict(
            base,
            tasks=["convert"],
            qtl_build="GRCh38",
            dosage="demo-data/dosage.tsv",
            traits="demo-data/traits.tsv",
            covariates="demo-data/cov.tsv",
            window_bp=60000,
        ),
        "demo-gcta": dict(
            base,
            tasks=["greml", "cojo"],
            bfile="demo-data/cohort",
            pheno="demo-data/phenotype.txt",
            ancestry="SIM",
            ld_ancestry="SIM",
            ld_build="GRCh38",
        ),
        "demo-gwaslab": dict(base, tasks=["gwaslab"]),
    }
    for name, config in configs.items():
        with (studies / f"{name}.json").open("x", encoding="utf-8") as stream:
            json.dump(config, stream, indent=2)


def generate_burden(root: Path):
    """Independent example so existing GWAS workspaces can add the new studies."""
    root = root.resolve()
    data = root / "demo-burden-data"
    studies = root / "studies"
    if not studies.resolve().is_relative_to(root):
        raise ValueError("Studies directory outside workspace")
    studies.mkdir(parents=True, exist_ok=True)
    if data.exists() or any((studies / f"demo-burden{s}.json").exists() for s in ("", "-cc")):
        raise ValueError("Burden demo exists. Use 'hga run demo-burden' or a fresh workspace.")
    data.mkdir()
    rng = np.random.default_rng(931)
    n = 400
    samples = [f"B{i:03d}" for i in range(n)]
    calls = np.zeros((7, n), dtype=int)
    for row in calls[:-1]:
        row[rng.choice(n, size=7, replace=False)] = 1
    calls[-1, :100] = 1
    variants = pd.DataFrame({
        "SNP": [f"v{i}" for i in range(len(calls))], "CHR": 1,
        "POS": np.arange(100, 107), "EA": "A", "NEA": "G",
    })
    pd.concat([variants, pd.DataFrame(calls, columns=samples)], axis=1).to_csv(
        data / "dosage.tsv", index=False, sep="\t"
    )
    groups = variants.assign(SET=["A"] * 3 + ["B"] * 3 + ["common"])
    groups[["SET", "SNP", "EA", "NEA"]].to_csv(data / "sets.tsv", index=False, sep="\t")
    cov = rng.normal(size=n)
    score = calls[:3].sum(axis=0)
    y = 1.2 * score + cov + rng.normal(size=n)
    status = rng.binomial(1, np.where(score > 0, 0.7, 0.25))
    pd.DataFrame({"IID": samples, "PC1": cov}).to_csv(data / "cov.tsv", index=False, sep="\t")
    for suffix, model, trait in [("", "linear", y), ("-cc", "fisher", status)]:
        filename = f"pheno{suffix}.tsv"
        pd.DataFrame({"IID": samples, "Y": trait}).iloc[::-1].to_csv(
            data / filename, index=False, sep="\t"
        )
        config = dict(
            synthetic=True, tasks=["burden"], build="GRCh38", burden_model=model,
            dosage=f"{data.name}/dosage.tsv", variant_sets=f"{data.name}/sets.tsv",
            burden_pheno=f"{data.name}/{filename}",
        )
        if model == "linear":
            config["covariates"] = f"{data.name}/cov.tsv"
        with (studies / f"demo-burden{suffix}.json").open("x", encoding="utf-8") as stream:
            json.dump(config, stream, indent=2)
