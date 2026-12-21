import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy.stats import t

from hga.agent import propose
from hga.analysis import align, cis_qtl, gwas, read_table
from hga.backends import check_plink, command_lines
from hga.demo import generate
from hga.engine import digest, run, verify
from hga.plan import Study, plan


@pytest.fixture(scope="module")
def root(tmp_path_factory):
    root = tmp_path_factory.mktemp("data")
    generate(root)
    return root


def test_smoke_and_replay(root):
    first = run(root, "demo")
    out = root / first["report"]
    audit = json.loads(out.with_name("manifest.json").read_bytes())
    assert audit["status"] == "completed"
    assert audit["metrics"]["align"] == {
        "same": 37,
        "swap": 1,
        "palindromic": 1,
        "aligned_pairs": 38,
    }
    for filename, fingerprint in audit["outputs"].items():
        assert digest(out.parent / filename) == fingerprint
    again = run(root, "demo", ["cis_qtl"])
    assert again["run_id"] != first["run_id"]
    assert digest((root / again["report"]).with_name("cis.tsv")) == audit["outputs"]["cis.tsv"]
    assert verify(root, first["run_id"])["verified"]
    out.write_text("edited", encoding="utf-8")
    assert verify(root, first["run_id"])["changes"] == ["outputs/report.md"]


def test_every_pair_against_full_ols(root, tmp_path):
    # Independent numerical reference: SVD least squares on the full design, no residualization.
    _, study, files, _ = plan(root, "demo")
    result, info = cis_qtl(files, study.window_bp, tmp_path)
    dosage = pd.read_csv(files["dosage"], sep="\t", index_col="SNP")
    traits = pd.read_csv(files["traits"], sep="\t", index_col="FEATURE")
    cov = pd.read_csv(files["covariates"], sep="\t", index_col="IID")
    assert info["tested_pairs"] == 39
    assert set(result.DIST).issuperset({-60000, 60000})
    for row in result.itertuples():
        y = traits.loc[row.FEATURE, cov.index].to_numpy(float)
        X = np.column_stack(
            [np.ones(len(y)), cov.PC1, dosage.loc[row.SNP, cov.index].to_numpy(float)]
        )
        beta, rss, rank, _ = np.linalg.lstsq(X, y, rcond=None)
        df = len(y) - rank
        se = np.sqrt(np.linalg.inv(X.T @ X)[-1, -1] * rss[0] / df)
        p = 2 * t.sf(abs(beta[-1] / se), df)
        np.testing.assert_allclose(
            [row.BETA, row.SE, row.P], [beta[-1], se, p], rtol=1e-9, atol=1e-15
        )


@pytest.mark.parametrize(
    "fault, message",
    [
        ("missing", "sample IDs"),
        ("duplicate", "Duplicate"),
        ("collinear", "collinear"),
        ("invalid_dose", "dosage"),
        ("constant", "constant"),
    ],
)
def test_invalid_cis_inputs(root, tmp_path, fault, message):
    _, study, files, _ = plan(root, "demo")
    key = {"collinear": "covariates", "invalid_dose": "dosage"}.get(fault, "traits")
    data = read_table(files[key])
    if fault == "missing":
        data = data.drop(columns="S000")
    elif fault == "duplicate":
        data = data.rename(columns={"S000": "S001"})
    elif fault == "collinear":
        data["c"] = data.PC1
    elif fault == "constant":
        data.iloc[0, 3:] = "1"
    else:
        data.loc[0, "S001"] = "3"
    files[key] = tmp_path / "invalid.tsv"
    data.to_csv(files[key], index=False, sep="\t")
    with pytest.raises(ValueError, match=message):
        cis_qtl(files, study.window_bp, tmp_path)


def test_orientation_audit(root, tmp_path):
    _, study, files, _ = plan(root, "demo")
    a, _ = gwas(files["summary"], tmp_path)
    b, _ = cis_qtl(files, study.window_bp, tmp_path)
    a.loc[a.SNP == "sim81", "POS"] += 1
    a.loc[a.SNP == "sim83", "NEA"] = "C"
    align(a[a.SNP != "sim84"], b, tmp_path)
    table = pd.read_csv(tmp_path / "alignment.tsv", sep="\t", index_col="SNP")
    assert table.loc["sim80", "QTL_BETA_ON_GWAS_EA"] == -table.loc["sim80", "BETA_QTL"]
    assert table.loc["sim80", "QTL_BETA_ON_GWAS_EA"] > 0
    for snp, reason in zip(
        ["sim81", "sim82", "sim83", "sim84"],
        ["position_conflict", "palindromic", "allele_conflict", "absent"],
        strict=True,
    ):
        assert table.loc[snp, "STATUS"] == reason
        assert pd.isna(table.loc[snp, "QTL_BETA_ON_GWAS_EA"])


def test_plink_frequency_and_build(root, tmp_path):
    _, study, files, _ = plan(root, "demo-gcta")
    data, _ = gwas(files["summary"], tmp_path)
    data.loc[0, ["EA", "NEA"]] = ["G", "A"]
    data.loc[0, "EAF"] = 1 - data.loc[0, "EAF"]
    assert check_plink(files, "cojo", data)["max_eaf_gap"] < 1e-12
    data.loc[1, "EAF"] = 0.99
    with pytest.raises(ValueError, match="EAF gap"):
        check_plink(files, "cojo", data)
    data.loc[3, "POS"] += 1
    with pytest.raises(ValueError, match="Coordinate"):
        check_plink(files, "cojo", data)
    (root / "studies" / "mismatch.json").write_text(
        study.model_copy(update={"ld_build": "GRCh37"}).model_dump_json()
    )
    assert any("LD build" in b for b in plan(root, "mismatch")[0]["blockers"])


def test_failed_run_is_auditable(tmp_path):
    (tmp_path / "studies").mkdir()
    (tmp_path / "studies" / "bad.json").write_text(
        '{"tasks":["gwas"],"summary":"bad.csv","build":"GRCh37"}'
    )
    (tmp_path / "bad.csv").write_text(
        "SNP,CHR,POS,EA,NEA,EAF,BETA,SE,P,N\nv1,1,12,T,G,0.2,1,0.2,0,800"
    )
    with pytest.raises(RuntimeError, match="P=0"):
        run(tmp_path, "bad")
    [manifest] = list(tmp_path.glob("runs/*/manifest.json"))
    assert json.loads(manifest.read_bytes())["status"] == "failed"
    assert not manifest.with_name("report.md").exists()


def test_plan_and_boundaries(root):
    assert propose(root, "demo", "GWAS 和 QTL 效应对齐")["steps"] == ["gwas", "cis_qtl", "align"]
    with pytest.raises(ValueError):
        propose(root, "demo", "trans-QTL")
    with pytest.raises(ValueError):
        plan(root, "../demo")
    with pytest.raises(ValueError):
        plan(root, "demo", ["clawbio"])
    study = Study(tasks=["clawbio"], rsid="rs123", build="GRCh38")
    (root / "studies" / "network.json").write_text(study.model_dump_json())
    assert not plan(root, "network")[0]["ready"]
    assert command_lines("clawbio", study, {}, "clawbio")[0] == [
        "clawbio",
        "run",
        "gwas",
        "--rsid",
        "rs123",
        "--output",
        "lookup",
    ]
    study = Study(tasks=["gwas"], summary="../outside.csv", build="GRCh38")
    (root / "studies" / "escape.json").write_text(study.model_dump_json())
    assert not plan(root, "escape")[0]["ready"]


def test_sbayesr_contract(root):
    s = Study(
        tasks=["sbayesr"],
        build="GRCh38",
        ld_build="GRCh38",
        ancestry="SIM",
        ld_ancestry="SIM",
        ldm="chr1.ldm.sparse",
        summary="demo-data/gwas.tsv",
    )
    lines = command_lines("sbayesr", s, {"ldm.bin": Path("chr1.ldm.sparse.bin")}, "gctb")
    assert lines == [
        [
            "gctb",
            "--sbayes",
            "R",
            "--ldm",
            "chr1.ldm.sparse",
            "--gwas-summary",
            "gwas.ma",
            "--chain-length",
            "10000",
            "--burn-in",
            "2000",
            "--seed",
            "17",
            "--out",
            "sbayesr",
        ]
    ]
    (root / "studies" / "sbayes.json").write_text(
        s.model_copy(update={"burn_in": 10000}).model_dump_json()
    )
    problems = plan(root, "sbayes")[0]["blockers"]
    for code in ("ldm.bin", "ldm.info", "burn_in"):
        assert any(code in msg for msg in problems)
