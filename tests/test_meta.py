import json
import os
import sys

import pandas as pd
import pytest

from hga.analysis import gwas
from hga.engine import run, verify
from hga.plan import plan

HEADER = "SNP,CHR,POS,EA,NEA,EAF,BETA,SE,P,N\n"
A = "rs1,1,1,A,C,0.2,0.1,0.1,0.31731,100\nrs2,1,2,C,G,0.3,0.2,0.2,0.31731,100\n"
B = "rs1,1,1,C,A,0.7,-0.6,0.2,0.0027,200\n"


def register(root, task="meta_ivw", **extra):
    (root / "studies").mkdir(exist_ok=True)
    (root / "A 1.csv").write_text(HEADER + A)
    (root / "B.csv").write_text(HEADER + B)
    study = {"tasks": [task], "synthetic": True, "build": "GRCh38", "outcome_type": "quant",
                 "meta_overlap": "independent", "meta_studies": ["A 1.csv", "B.csv"]}
    study.update(extra)
    (root / "studies/meta.json").write_text(json.dumps(study))


def test_ivw_numeric_and_hashes(tmp_path):
    register(tmp_path, meta_studies=["A 1.csv", "B.csv", "C.csv"])
    (tmp_path / "B.csv").write_text(
        HEADER + B + "rs3,1,3,C,T,0.2,0.3,0.2,0.13,200\nrs4,2,3,A,G,0.2,0.3,0.2,0.13,200\n"
    )
    (tmp_path / "C.csv").write_text(HEADER + "rs3,1,3,C,T,0.3,0.2,0.5,0.69,100\n")
    info = run(tmp_path, "meta")
    metrics = info["metrics"]["meta_ivw"]
    assert metrics["singletons"] == metrics["palindromic_rows_removed"] == 1
    assert metrics["shared_variants"] == 2
    assert metrics["rows_reoriented"] == 3
    output = (tmp_path / info["report"]).parent / "meta_ivw_fixed.tsv"
    data = pd.read_csv(output, sep="\t").set_index("SNP")
    assert set(data.index) == {"rs1", "rs3"}
    rs1 = data.loc["rs1"]
    assert (rs1.K, rs1.N, rs1.EA, rs1.NEA) == (2, 300, "A", "C")
    assert rs1.EAF == pytest.approx(80 / 300)
    assert rs1.BETA == pytest.approx((100 * 0.1 + 25 * 0.6) / 125)
    assert rs1.SE == pytest.approx(125 ** -0.5)
    assert rs1.Q == pytest.approx(5)
    assert rs1.P_HET == pytest.approx(0.025347318677)
    assert rs1.I2_PCT == pytest.approx(80)
    assert data.loc["rs3", "EA"] == "T"
    assert data.loc["rs3", "BETA"] == pytest.approx(-(25 * 0.3 + 4 * 0.2) / 29)
    assert data.loc["rs3", "I2_PCT"] == 0
    assert gwas(output, tmp_path)[1]["variants"] == 2
    assert verify(tmp_path, info["run_id"])["verified"]
    (tmp_path / "C.csv").write_text(HEADER + B)
    assert "inputs/meta_studies[2]" in verify(tmp_path, info["run_id"])["changes"]


@pytest.mark.parametrize("extra", [
    {"meta_overlap": None}, {"meta_overlap": "estimate"}, {"outcome_type": None},
    {"meta_scheme": "samplesize"}, {"meta_studies": ["B.csv"]},
    {"meta_studies": ["B.csv", "./B.csv"]}, {"meta_studies": ["B.csv", "../B.csv"]},
])
def test_plan_rejects_invalid_meta(tmp_path, extra):
    register(tmp_path, **extra)
    assert not plan(tmp_path, "meta")[0]["ready"]


@pytest.mark.parametrize("content,match", [
    (A, "Duplicate GWAS"), (B + B, "Duplicate"), (B.replace(",1,1,", ",1,2,"), "Conflicting"),
    (B.replace("C,A", "G,A"), "Conflicting"), (B.replace("rs1", "rs4"), "No non-palindromic"),
])
def test_qc_before_pooling(tmp_path, content, match):
    register(tmp_path)
    (tmp_path / "B.csv").write_text(HEADER + content)
    with pytest.raises(RuntimeError, match=match):
        run(tmp_path, "meta")


@pytest.mark.parametrize("scheme,overlap", [
    ("stderr", "independent"), ("samplesize", "independent"), ("samplesize", "estimate")
])
def test_metal_script_and_contract(tmp_path, monkeypatch, scheme, overlap):
    register(tmp_path, "metal", meta_scheme=scheme, meta_overlap=overlap)
    monkeypatch.setattr("hga.plan.executable", lambda _: sys.executable)

    def fake(cmd, out, label, commands):
        assert cmd[1:] == ["metal.txt"]
        script = (out / "metal.txt").read_text()
        assert "SCHEME " + scheme.upper() in script and "A 1.csv" not in script
        assert "PROCESSFILE metal_cohort_2.tsv" in script
        df = pd.read_csv(out / "metal_cohort_2.tsv", sep="\t")
        assert df.loc[0, ["SNP", "A1", "A2", "BETA"]].tolist() == ["rs1", "A", "C", 0.6]
        columns = "Chromosome Position MarkerName Allele1 Allele2 P-value Direction "
        values = "1 1 rs1 a c 0.025 ++ "
        if scheme == "stderr":
            columns += "Effect StdErr"
            values += "0.2 0.089442719100"
        else:
            columns += "Weight Zscore"
            values += "300 2.24"
        if overlap == "estimate":
            assert script.index("OVERLAP ON") < script.index("PROCESSFILE")
            assert "HETEROGENEITY" not in script
            columns += " N"
            values += " 290"
        else:
            assert "OVERLAP ON" not in script and "ANALYZE HETEROGENEITY" in script
            columns += " HetISq HetDf HetPVal"
            values += " 80 1 0.025"
        (out / "metal.log").write_text("## Samples overlap for 10000 marker(s)\n")
        (out / "metal1.tbl").write_text((columns + "\n" + values + "\n").replace(" ", "\t"))

    monkeypatch.setattr("hga.backends.execute", fake)
    info = run(tmp_path, "meta")
    folder = (tmp_path / info["report"]).parent
    assert (folder / "metal_shared.tsv").is_file() == (scheme == "samplesize")
    assert (folder / "metal_fixed.tsv").is_file() == (scheme == "stderr")


def test_plink_log_odds_and_invalid_return(tmp_path, monkeypatch):
    register(tmp_path, "plink_meta", outcome_type="cc")
    monkeypatch.setattr("hga.plan.executable", lambda _: sys.executable)
    odds = "1.2214"

    def fake(cmd, out, label, commands):
        assert cmd[1:] == ["--meta-analysis", "plink_meta_cohort_1.tsv", "plink_meta_cohort_2.tsv",
                           "+", "logscale", "study", "--out", "plink_meta"]
        (out / "plink_meta.meta").write_text(
            "CHR BP SNP A1 A2 N P P(R) OR OR(R) Q I\n"
            f"1 1 rs1 A C 2 0.02535 0.1 {odds} 1.3 0.0253 80\n"
        )

    monkeypatch.setattr("hga.backends.execute", fake)
    assert run(tmp_path, "meta")["metrics"]["plink_meta"]["shared_variants"] == 1
    odds = "0.2000"
    with pytest.raises(RuntimeError, match="cross-check"):
        run(tmp_path, "meta")


@pytest.mark.skipif(os.getenv("HGA_TEST_PLINK") != "1", reason="requires PLINK 1.9")
@pytest.mark.parametrize("outcome", ["quant", "cc"])
def test_real_plink_meta(tmp_path, outcome):
    register(tmp_path, "plink_meta", outcome_type=outcome)
    info = run(tmp_path, "meta")
    result = pd.read_csv((tmp_path / info["report"]).parent / "plink_meta.meta", sep=r"\s+")
    assert result.SNP.tolist() == ["rs1"]
    assert result.loc[0, "P"] == pytest.approx(0.02534732, abs=5e-5)
    assert result.loc[0, "I"] == pytest.approx(80)
    assert verify(tmp_path, info["run_id"])["verified"]

def test_metal_request_matches_registration(tmp_path):
    from hga.agent import propose

    register(tmp_path, "metal")
    assert propose(tmp_path, "meta", "METAL 逆方差加权 GWAS meta")["steps"] == ["metal"]
    with pytest.raises(ValueError, match="METAL scheme"):
        propose(tmp_path, "meta", "METAL 样本量加权 GWAS meta")
    with pytest.raises(ValueError, match="METAL scheme"):
        propose(tmp_path, "meta", "METAL 共享对照")
    register(tmp_path, "metal", meta_scheme="samplesize", meta_overlap="estimate")
    settings = propose(tmp_path, "meta", "METAL 样本量加权，校正样本重叠")["meta_settings"]
    assert settings == {"cohorts": 2, "scheme": "samplesize", "overlap": "estimate",
                        "outcome_type": "quant"}


@pytest.mark.skipif(os.getenv("HGA_TEST_METAL") != "1", reason="requires current METAL")
@pytest.mark.parametrize("scheme", ["stderr", "samplesize"])
def test_real_metal(tmp_path, scheme):
    register(tmp_path, "metal", meta_scheme=scheme)
    info = run(tmp_path, "meta")
    native = pd.read_csv((tmp_path / info["report"]).parent / "metal1.tbl", sep="\t").iloc[0]
    assert native.MarkerName == "rs1" and native.Direction == "++"
    if scheme == "stderr":
        assert native.Effect == pytest.approx(.2)
        assert native.HetISq == pytest.approx(80)
    else:
        assert native.Zscore == pytest.approx((1 + 3 * 2**.5) / 3**.5, abs=.001)
    assert verify(tmp_path, info["run_id"])["verified"]
