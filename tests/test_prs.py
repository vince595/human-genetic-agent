"""Boundary contracts plus an optional dosage oracle using the real PLINK 2 executable."""

import json
import os
import sys

import numpy as np
import pandas as pd
import pytest

from hga import backends
from hga.agent import match_tasks
from hga.demo import write_plink
from hga.engine import run, verify
from hga.plan import plan


@pytest.mark.parametrize(
    "question,expected",
    [
        ("fit gctb sbayesrc", "sbayesrc"),
        ("gctb sbayesrc prs", "prs_sbayesrc"),
        ("gctb prs", "prs_sbayesr"),
        ("用已有 gctb 权重计算多基因评分", "prs_score"),
        ("apply sbayesrc.snpres to score", "prs_score"),
        ("score existing gctb weights", "prs_score"),
        ("prs-cs", "prs_cs"),
    ],
)
def test_model_vs_projection(question, expected):
    assert match_tasks(question) == [expected]


@pytest.fixture
def study(tmp_path):
    samples = [f"S{i}" for i in range(60)]
    dosage = np.tile([[0, 1, 2], [2, 0, 1], [0, 0, 1]], (1, 20))
    variants = pd.DataFrame(
        {
            "SNP": ["a", "b", "c"],
            "CHR": 1,
            "POS": [20, 40, 60],
            "EA": ["A", "C", "A"],
            "NEA": ["G", "A", "T"],
        }
    )
    write_plink(tmp_path / "target", variants, samples, dosage)
    variants.loc[1, ["EA", "NEA"]] = ["A", "C"]
    variants["BETA"] = [1.5, -0.25, 999]
    variants.to_csv(tmp_path / "weights.tsv", sep="\t", index=False)
    variants.assign(EAF=0.35, SE=0.2, P=0.01, N=1000).to_csv(
        tmp_path / "gwas.tsv", sep="\t", index=False
    )
    (tmp_path / "studies").mkdir()

    def register(task="prs_score", **kwargs):
        config = {
            "tasks": [task],
            "build": "GRCh37",
            "synthetic": True,
            "ancestry": "EUR",
            "prs_target": "target",
            "prs_target_build": "GRCh37",
            "prs_target_ancestry": "EAS",
        }
        if task == "prs_score":
            config["prs_weights"] = "weights.tsv"
        else:
            config.update(summary="gwas.tsv", ld_build="GRCh37", ld_ancestry="EUR")
        (tmp_path / "studies/p.json").write_text(json.dumps({**config, **kwargs}))

    register()
    return register


def mock_project(argv, out, label, commands):
    commands.append({"argv": argv, "exit": 0, "log": label + ".log"})
    assert argv[3] == "--score" and argv[5:8] == ["1", "4", "6"]
    assert "cols=fid,nallele,scoresums" in argv
    weights = pd.read_csv(out / argv[4], sep="\t")
    assert weights.SNP.tolist() == ["a", "b"] and weights.EA.tolist() == ["A", "A"]
    assert weights.BETA.tolist() == [1.5, -0.25]
    (out / (argv[-1] + ".sscore.vars")).write_text("a\nb\n")
    (out / (argv[-1] + ".sscore")).write_text(
        "#FID IID ALLELE_CT BETA_SUM\n" + "".join(f"S{i} S{i} 4 1.0\n" for i in range(60))
    )


@pytest.mark.parametrize("corruption", [None, "bad_id", "missing_variant", "nan"])
def test_projection(tmp_path, monkeypatch, study, corruption):
    monkeypatch.setenv("HGA_PLINK2", sys.executable)

    def project(argv, out, label, commands):
        mock_project(argv, out, label, commands)
        file = out / "prs_score.sscore"
        if corruption == "bad_id":
            file.write_text(file.read_text().replace("S1 ", "S2 "))
        elif corruption == "nan":
            file.write_text(file.read_text().replace("1.0", "NaN"))
        elif corruption == "missing_variant":
            (out / "prs_score.sscore.vars").write_text("b\n")

    monkeypatch.setattr(backends, "execute", project)
    if corruption:
        with pytest.raises(RuntimeError, match="PLINK 2"):
            run(tmp_path, "p")
        return
    info = run(tmp_path, "p")
    metrics = info["metrics"]["prs_score"]
    assert metrics["samples"] == 60 and metrics["matched"] == 2
    assert metrics["ambiguous_removed"] == 1 and metrics["cross_ancestry"]
    assert verify(tmp_path, info["run_id"])["verified"]
    (tmp_path / "weights.tsv").write_text("changed")
    assert not verify(tmp_path, info["run_id"])["verified"]


@pytest.mark.parametrize(
    "column,value",
    [
        ("SNP", "b"),
        ("POS", 99),
        ("EA", "T"),
        ("BETA", "Inf"),
        ("SNP", "missing"),
    ],
)
def test_bad_weights(tmp_path, study, monkeypatch, column, value):
    monkeypatch.setenv("HGA_PLINK2", sys.executable)
    data = pd.read_csv(tmp_path / "weights.tsv", sep="\t", dtype=str)
    data.loc[0, column] = str(value)
    data.to_csv(tmp_path / "weights.tsv", sep="\t", index=False)
    monkeypatch.setattr(
        backends, "execute", lambda *args: pytest.fail("invalid input reached PLINK")
    )
    with pytest.raises(RuntimeError, match="Duplicate|conflict|Nonfinite|Insufficient"):
        run(tmp_path, "p")


def test_ld_and_build_guard(tmp_path, study):
    study(prs_target_build="GRCh38")
    assert any("genome builds" in e for e in plan(tmp_path, "p")[0]["blockers"])
    study("prs_sbayesr", ldm="reference.ldm.sparse")
    assert plan(tmp_path, "p")[0]["steps"] == ["gwas", "sbayesr", "prs_sbayesr"]
    study("prs_cs", ld_ancestry="EAS")
    assert any("LD build and ancestry" in e for e in plan(tmp_path, "p")[0]["blockers"])


def test_prscs_projection(tmp_path, study, monkeypatch):
    monkeypatch.setenv("HGA_PLINK2", sys.executable)
    panel = tmp_path / "ldblk_1kg_eur"
    panel.mkdir()
    for name in ("PRScs.py", "parse_genet.py", "mcmc_gtb.py", "gigrnd.py"):
        (tmp_path / name).write_text("# fixture")
    monkeypatch.setenv("HGA_PRSCS", str(tmp_path / "PRScs.py"))
    (panel / "snpinfo_1kg_hm3").write_text("index")
    study(
        "prs_cs",
        prs_ldpanel="ldblk_1kg_eur/snpinfo_1kg_hm3",
        prs_n_gwas=1000,
        prs_chromosomes=[1],
        prs_phi=0.01,
    )
    assert any("hdf5" in e for e in plan(tmp_path, "p")[0]["blockers"])
    block = panel / "ldblk_1kg_chr1.hdf5"
    block.write_text("LD fixture")

    def execute(argv, out, label, commands):
        if label == "prscs_fit":
            assert "--chrom=1" in argv and "--phi=0.01" in argv and "--n_gwas=1000" in argv
            df = pd.read_csv(out / "prscs.txt", sep="\t")
            assert list(df) == ["SNP", "A1", "A2", "BETA", "SE"] and list(df.SNP) == ["a", "b"]
            (out / "prscs_pst_eff_a1_b0.5_phi1e-02_chr1.txt").write_text(
                "1 a 20 A G 1.5\n1 b 40 A C -0.25\n"
            )
        else:
            mock_project(argv, out, label, commands)

    monkeypatch.setattr(backends, "execute", execute)
    info = run(tmp_path, "p")
    assert info["metrics"]["prs_cs"]["matched"] == 2
    assert info["metrics"]["prs_cs"]["pre_fit_ambiguous_removed"] == 1
    block.write_text("modified")
    assert not verify(tmp_path, info["run_id"])["verified"]


@pytest.mark.parametrize("project", [False, True])
def test_sbayesrc_projection(tmp_path, study, monkeypatch, project):
    for tool in ("HGA_PLINK2", "HGA_GCTB"):
        monkeypatch.setenv(tool, sys.executable)
    (tmp_path / "ldm.info").write_text("Block Chr Start SNP End SNP Count\n1 1 0 a 1 b 2\n")
    (tmp_path / "snp.info").write_text("index")
    (tmp_path / "annot").write_text("SNP Intercept Ann\na 1 0\nb 1 1\n")
    task = "prs_sbayesrc" if project else "sbayesrc"
    study(task, prs_eigen="ldm.info", prs_annot="annot")
    if not project:
        study(
            task,
            prs_eigen="ldm.info",
            prs_annot="annot",
            prs_target=None,
            prs_target_build=None,
            prs_target_ancestry=None,
        )
        monkeypatch.setenv("HGA_PLINK2", "absent-plink2")
    assert any("block1.eigen.bin" in e for e in plan(tmp_path, "p")[0]["blockers"])
    (tmp_path / "block1.eigen.bin").write_text("LD fixture")

    def execute(argv, out, label, commands):
        if label == "rc_impute":
            assert "--impute-summary" in argv and "gwas.ma" in argv
            (out / "rc.imputed.ma").write_text("imputed")
        elif label == "rc_fit":
            assert argv[argv.index("--sbayes") + 1] == "RC" and "rc.imputed.ma" in argv
            (out / "sbayesrc.parRes").write_text("parameters")
            (out / "sbayesrc.snpRes").write_text(
                "Index Name Chrom Position A1 A2 A1Frq A1Effect SE PIP\n"
                "1 a 1 20 A G 0.5 1.5 1 .75\n2 b 1 40 A C 0.5 -0.25 1 .2\n"
            )
        else:
            mock_project(argv, out, label, commands)

    monkeypatch.setattr(backends, "execute", execute)
    info = run(tmp_path, "p")
    assert info["metrics"]["sbayesrc"]["output_rows"] == 2
    if project:
        assert info["metrics"]["prs_sbayesrc"]["matched"] == 2
    else:
        assert info["steps"] == ["gwas", "sbayesrc"]


@pytest.mark.skipif(os.getenv("HGA_TEST_PLINK2") != "1", reason="Opt in with HGA_TEST_PLINK2=1")
def test_real_plink2(tmp_path, study):
    info = run(tmp_path, "p")
    scores = pd.read_csv(tmp_path / "runs" / info["run_id"] / "prs_score.sscore", sep=r"\s+")
    # Variant b is weighted for the BIM's second allele. Palindromic c is excluded.
    np.testing.assert_allclose(scores.BETA_SUM, np.tile([0, 1, 2.75], 20))
