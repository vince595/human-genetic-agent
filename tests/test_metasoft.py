import json
import os
import shutil
import sys

import pandas as pd
import pytest

from hga.engine import run, verify
from hga.plan import plan


@pytest.fixture
def studies(tmp_path, monkeypatch):
    monkeypatch.setenv("HGA_JAVA", sys.executable)
    monkeypatch.setenv("HGA_METASOFT_JAR", str(tmp_path / "fixture.jar"))
    (tmp_path / "fixture.jar").write_text("contract test fixture")
    (tmp_path / "table.txt").write_text(
        "header\n" + "".join(f"{i} " + "0.5 " * 331 + "\n" for i in range(2, 51))
    )
    return _study(tmp_path)


def _study(tmp_path):
    header = "SNP,CHR,POS,EA,NEA,EAF,BETA,SE,P,N\n"
    (tmp_path / "a.csv").write_text(header + "rs1,1,1,A,C,0.2,0.1,0.1,0.31731,100\n")
    (tmp_path / "b.csv").write_text(header + "rs1,1,1,C,A,0.7,-0.6,0.2,0.0027,200\n")
    (tmp_path / "c.csv").write_text(header + "rs2,1,2,C,A,0.7,0.3,0.3,0.31731,300\n")
    config = {"tasks": ["metasoft"], "synthetic": True, "build": "GRCh38",
              "meta_studies": ["a.csv", "b.csv", "c.csv"], "meta_overlap": "independent",
              "outcome_type": "quant", "metasoft_table": "table.txt"}
    (tmp_path / "studies").mkdir()
    (tmp_path / "studies/m.json").write_text(json.dumps(config))
    return config


@pytest.mark.parametrize("re2", ["0.041", "1.1"])
def test_metasoft_contract(tmp_path, studies, monkeypatch, re2):
    def fake(cmd, out, label, commands):
        assert cmd[cmd.index("-jar") + 1] == str(tmp_path / "fixture.jar")
        assert cmd[cmd.index("-pvalue_table") + 1] == str(tmp_path / "table.txt")
        assert (out / "metasoft.input").read_text().split() == [
            "rs1", "0.1", "0.1", "0.6", "0.2", "NA", "NA"
        ]
        (out / "metasoft.out").write_text(
            "RSID #STUDY PVALUE_FE BETA_FE STD_FE PVALUE_RE BETA_RE STD_RE PVALUE_RE2 "
            "STAT1_RE2 STAT2_RE2 PVALUE_BE I_SQUARE Q PVALUE_Q TAU_SQUARE PVALUES MVALUES\n"
            f"rs1 2 0.0253473 0.2 0.0894427 0.17 0.32 0.25 {re2} 5 1 NA 80 5 0.0253473 0.1 "
            "0.31731 0.0027 NA NA NA NA\n"
        )

    monkeypatch.setattr("hga.backends.execute", fake)
    if re2 == "1.1":
        with pytest.raises(RuntimeError, match="Invalid METASOFT"):
            run(tmp_path, "m")
        return
    info = run(tmp_path, "m")
    assert info["metrics"]["metasoft"]["min_p_re2"] == 0.041
    output = (tmp_path / info["report"]).parent / "metasoft.tsv"
    row = pd.read_csv(output, sep="\t").iloc[0]
    assert (row.SNP, row.EA, row.NUM_STUDY, row.Q) == ("rs1", "A", 2, 5)
    assert verify(tmp_path, info["run_id"])["verified"]


def test_metasoft_dependencies(tmp_path, studies, monkeypatch):
    monkeypatch.delenv("HGA_METASOFT_JAR")
    (tmp_path / "table.txt").write_text("wrong")
    studies["meta_overlap"] = "estimate"
    (tmp_path / "studies/m.json").write_text(json.dumps(studies))
    errors = plan(tmp_path, "m")[0]["blockers"]
    for key in ("HGA_METASOFT_JAR", "HanEskinPvalueTable", "independent"):
        assert any(key in error for error in errors)

@pytest.mark.skipif(os.getenv("HGA_TEST_METASOFT") != "1", reason="requires METASOFT 2.0.1 and Java")
def test_real_metasoft(tmp_path):
    _study(tmp_path)
    shutil.copyfile(os.environ["HGA_TEST_RE2_TABLE"], tmp_path / "table.txt")
    info = run(tmp_path, "m")
    result = pd.read_csv((tmp_path / info["report"]).parent / "metasoft.tsv", sep="\t")
    assert result.SNP.tolist() == ["rs1"]
    row = result.iloc[0]
    assert row.NUM_STUDY == 2
    assert row.BETA_FE == pytest.approx(.2, abs=1e-6)
    assert row.BETA_RE == pytest.approx(.32, abs=1e-6)
    assert row.TAU_SQUARE == pytest.approx(.1, abs=1e-6)
    assert row.PVALUE_RE2 == pytest.approx(0.0192876, abs=1e-6)
    assert verify(tmp_path, info["run_id"])["verified"]
