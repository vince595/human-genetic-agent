import json
import os
import sys

import pandas as pd
import pytest

from hga.engine import run, verify
from hga.plan import plan


def register(root, **extra):
    (root / "studies").mkdir()
    header = "SNP,CHR,POS,EA,NEA,EAF,BETA,SE,P,N\n"
    (root / "study A.csv").write_text(
        header + "rs1,1,10,A,C,0.2,0.1,0.1,0.31731,100\nrs2,1,20,T,G,0.3,0.2,0.2,0.31731,100\n"
    )
    (root / "study B.csv").write_text(header + "rs1,1,10,C,A,0.7,-0.6,0.2,0.0027,200\n")
    spec = {"tasks": ["gwama"], "build": "GRCh38", "synthetic": True,
            "meta_overlap": "independent", "outcome_type": "quant",
            "meta_studies": ["study A.csv", "study B.csv"]}
    spec.update(extra)
    (root / "studies/demo.json").write_text(json.dumps(spec))


@pytest.mark.parametrize("outcome", ["quant", "cc"])
def test_gwama_both_estimators_and_scale(tmp_path, monkeypatch, outcome):
    register(tmp_path, outcome_type=outcome, tasks=["gwama", "gwas"], summary_from="gwama")
    monkeypatch.setattr("hga.plan.executable", lambda _: sys.executable)
    calls = []

    def fake(cmd, out, label, commands):
        calls.append(cmd)
        assert "-qt" in cmd
        assert cmd[1:4] == ["-i", "gwama.in", "-o"]
        names = (out / "gwama.in").read_text().splitlines()
        assert names == ["gwama_input_1.tsv", "gwama_input_2.tsv"]
        b = pd.read_csv(out / names[1], sep="\t")
        assert b.columns.tolist() == ["MARKERNAME", "EA", "NEA", "BETA", "SE"]
        assert b.iloc[0].tolist() == ["rs1", "A", "C", 0.6, 0.2]
        # Q=5, DL tau²=(5-1)/40=0.1, normalized weights 0.56 and 0.44.
        result = "0.32 0.248193 1.289317 0.197288" if "-r" in cmd else "0.2 0.089443 2.236068 0.025369"
        (out / (cmd[4] + ".out")).write_text(
            "rs_number reference_allele other_allele beta se z p-value q_statistic q_p-value i2 n_studies\n"
            f"rs1 A C {result} 5 0.025347 0.8 2\n"
        )

    monkeypatch.setattr("hga.backends.execute", fake)
    info = run(tmp_path, "demo", ["gwas"])
    assert info["steps"] == ["gwama", "gwas"]
    assert len(calls) == 2 and "-r" not in calls[0] and "-r" in calls[1]
    metrics = info["metrics"]["gwama"]
    assert metrics["effect_scale"] == ("log_odds" if outcome == "cc" else "linear")
    assert metrics["singletons"] == 1
    folder = (tmp_path / info["report"]).parent
    fixed = pd.read_csv(folder / "gwama_fixed.tsv", sep="\t")
    random = pd.read_csv(folder / "gwama_random.tsv", sep="\t")
    assert pd.read_csv(folder / "gwas.tsv", sep="\t").loc[0, "BETA"] == pytest.approx(0.2)
    assert fixed.SNP.tolist() == ["rs1"]
    assert fixed.loc[0, "BETA"] == pytest.approx(0.2)
    assert fixed.loc[0, "P"] == pytest.approx(.02534731868)
    assert fixed.loc[0, "P_GWAMA"] == pytest.approx(.025369)
    assert metrics["fixed_max_abs_p_diff"] == pytest.approx(.025369 - .02534731868)
    assert fixed.loc[0, "I2_PCT"] == pytest.approx(80)
    assert random.loc[0, "TAU2"] == pytest.approx(0.1)
    assert random.loc[0, "BETA"] == pytest.approx(0.32)
    assert verify(tmp_path, info["run_id"])["verified"]


@pytest.mark.parametrize("extra", [
    {"meta_overlap": "estimate"}, {"meta_scheme": "samplesize"}, {"meta_tau": "pm"},
    {"meta_studies": ["study A.csv", "study A.csv"]},
    {"meta_studies": ["study A.csv", "../study B.csv"]},
])
def test_gwama_blocks_incompatible_inputs(tmp_path, monkeypatch, extra):
    register(tmp_path, **extra)
    monkeypatch.setattr("hga.plan.executable", lambda _: sys.executable)
    assert not plan(tmp_path, "demo")[0]["ready"]


@pytest.mark.parametrize("bad,reason", [
    ("rs1 A C 0.2 0.089443 2.0 0.025369 5 0.0253 0.8 2", "Z disagrees"),
    ("rs1 A C 0.2 0.089443 2.236068 0.05 5 0.0253 0.8 2", "association P"),
    ("rs1 C A 0.2 0.089443 2.236068 0.025347 5 0.0253 0.8 2", "orientation"),
    ("rs1 A C 1.2214 0.089443 2.236068 0.025347 5 0.0253 0.8 2", "beta disagrees"),
    ("rs1 A C 0.2 0.089443 2.236068 0.025347 5 -1 0.8 2", "Invalid GWAMA"),
])
def test_gwama_checks_native_results(tmp_path, monkeypatch, bad, reason):
    register(tmp_path, outcome_type="cc")
    monkeypatch.setattr("hga.plan.executable", lambda _: sys.executable)

    def fake(cmd, out, label, commands):
        (out / "gwama_fixed.out").write_text(
            "rs_number reference_allele other_allele beta se z p-value q_statistic q_p-value i2 n_studies\n"
            + bad + "\n"
        )

    monkeypatch.setattr("hga.backends.execute", fake)
    with pytest.raises(RuntimeError, match=reason):
        run(tmp_path, "demo")


@pytest.mark.skipif(os.getenv("HGA_TEST_GWAMA") != "1", reason="requires GWAMA 2.2.2")
def test_real_gwama(tmp_path):
    register(tmp_path)
    info = run(tmp_path, "demo")
    assert info["metrics"]["gwama"]["positive_tau2"] == 1
    assert verify(tmp_path, info["run_id"])["verified"]
