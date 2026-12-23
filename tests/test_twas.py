"""TWAS interface and failure-path tests. Fixtures do not implement either TWAS method."""

import json
import re
import sqlite3
import sys
from pathlib import Path

import pytest

from hga import twas
from hga.agent import match_tasks
from hga.engine import run, verify
from hga.plan import plan


def register(root, **fields):
    (root / "studies").mkdir(exist_ok=True)
    data = {"synthetic": True, "build": "GRCh38", "ancestry": "SIM", "ld_build": "GRCh38",
                "ld_ancestry": "SIM", "twas_build": "GRCh38", "summary": "input.tsv"}
    (root / "studies/twas.json").write_text(json.dumps({**data, **fields}))
    (root / "input.tsv").write_text(
        "SNP\tCHR\tPOS\tEA\tNEA\tEAF\tBETA\tSE\tP\tN\n"
        "rs1\t1\t11\tG\tA\t0.5\t-0.2\t0.1\t0.0455\t500\n"
        "rs2\t1\t12\tT\tA\t0.5\t0.3\t0.1\t0.0027\t500\n"
    )


@pytest.fixture
def panels(tmp_path, monkeypatch):
    monkeypatch.setenv("HGA_METAXCAN_PYTHON", sys.executable)
    for script in ("SPREDIXCAN", "SMULTIXCAN"):
        monkeypatch.setenv("HGA_" + script + "_SCRIPT", str(Path(__file__).resolve()))
    for tissue in ("brain", "liver"):
        db = sqlite3.connect(tmp_path / f"{tissue}.db")
        db.execute("CREATE TABLE weights(rsid,gene,weight,ref_allele,eff_allele)")
        db.close()
    for name in ("brain", "liver", "joint"):
        (tmp_path / f"{name}.txt").write_text("GENE RSID1 RSID2 VALUE\nX rs1 rs1 0.1\n")
    (tmp_path / "models.tsv").write_text(
        "model\tcovariance\nbrain.db\tbrain.txt\nliver.db\tliver.txt\n"
    )
    return {"tasks": ["spredixcan", "smultixcan"], "predixcan_model": "brain.db",
                "predixcan_covariance": "brain.txt", "multixcan_models": "models.tsv",
                "multixcan_covariance": "joint.txt"}


def test_twas_single_and_joint(tmp_path, panels, monkeypatch):
    register(tmp_path, **panels, metaxcan_h2=0.25, metaxcan_n=500)
    seen = []

    def fake(cmd, out, label, commands):
        def arg(name):
            return cmd[cmd.index("--" + name) + 1]

        seen.append(label)
        assert "--throw" in cmd and arg("zscore_column") == "Z"
        assert Path(arg("gwas_file")).read_text().splitlines() == [
            "SNP\tA1\tA2\tZ", "rs1\tG\tA\t-2.0"
        ]
        if label == "smultixcan":
            assert "--gwas_h2" not in cmd
            assert re.search(arg("models_name_filter"), "brain.db")
            assert not re.search(arg("models_name_filter"), "other.db")
            assert re.match(arg("models_name_pattern"), "brain.db")[1] == "brain"
            assert re.match(arg("metaxcan_file_name_parse_pattern"), "brain.csv")[1] == "brain"
            assert {p.name for p in Path(arg("metaxcan_folder")).glob("*.csv")} == {
                "brain.csv", "liver.csv"
            }
            Path(arg("output")).write_text(
                "gene\tpvalue\tn\tn_indep\tstatus\nX\t0.05\t2\t1\t0\nY\tNA\tNA\tNA\t-2\n"
            )
        else:
            assert arg("gwas_h2") == "0.25" and arg("gwas_N") == "500"
            assert Path(arg("model_db_path")).stem == Path(arg("covariance")).stem
            Path(arg("output_file")).write_text("gene,zscore,pvalue\nX,-2,0.0455\n")

    monkeypatch.setattr("hga.backends.execute", fake)
    info = run(tmp_path, "twas")
    assert seen == ["spredixcan", "tissue_0", "tissue_1", "smultixcan"]
    assert info["metrics"]["spredixcan"]["palindromic_removed"] == 1
    assert info["metrics"]["smultixcan"]["tissues"] == 2
    assert info["metrics"]["smultixcan"]["skipped_rows"] == 1
    assert verify(tmp_path, info["run_id"])["verified"]
    with (tmp_path / "liver.txt").open("a") as handle:
        handle.write("Y rs1 rs1 0.1\n")
    assert not verify(tmp_path, info["run_id"])["verified"]


@pytest.mark.parametrize("field,value,blocker", [
    ("metaxcan_h2", 0.3, "metaxcan_n"),
    ("twas_build", "GRCh37", "build"),
    ("ld_ancestry", "OTHER", "ancestry"),
    ("metaxcan_snp_key", "varID", "weights"),
    ("predixcan_covariance", "models.tsv", "covariance"),
])
def test_plan_guards(tmp_path, panels, field, value, blocker):
    register(tmp_path, **{**panels, field: value})
    assert any(blocker in s for s in plan(tmp_path, "twas")[0]["blockers"])


def test_untrusted_indices(tmp_path, panels):
    register(tmp_path, **panels)
    index = tmp_path / "models.tsv"
    index.write_text(index.read_text().replace("liver.db", "../liver.db"))
    assert any("unsafe" in e for e in plan(tmp_path, "twas")[0]["blockers"])
    index.write_text(index.read_text().replace("../liver.db", "brain.db"))
    assert any("distinct" in e for e in plan(tmp_path, "twas")[0]["blockers"])


def test_fusion(tmp_path, monkeypatch):
    monkeypatch.setenv("HGA_FUSION_SCRIPT", str(Path(__file__).resolve()))
    monkeypatch.setenv("HGA_RSCRIPT", sys.executable)
    register(tmp_path, tasks=["fusion"], fusion_chrom=1, bfile="panel1",
             fusion_weights="index.pos", fusion_model="enet")
    index = tmp_path / "index.pos"
    index.write_text("WGT ID CHR P0 P1\n../bad.RDat X 1 1 100\n")
    (tmp_path / "panel1.bed").write_bytes(b"\x6c\x1b\x01\x02")
    (tmp_path / "panel1.bim").write_text("1 rs1 0 11 G A\n")
    (tmp_path / "panel1.fam").write_text("A A 0 0 0 -9\n")
    assert any("unsafe" in e for e in plan(tmp_path, "twas")[0]["blockers"])
    index.write_text("WGT ID CHR P0 P1\nX.RDat X 1 1 100\nY.RDat Y 2 2 200\n")
    (tmp_path / "X.RDat").write_text("fixture")

    def fake(cmd, out, label, commands):
        assert Path(cmd[cmd.index("--ref_ld_chr") + 1] + "1.bed") == tmp_path / "panel1.bed"
        assert "Y.RDat" not in (out / "fusion.pos").read_text()
        assert cmd[-2:] == ["--force_model", "enet"]
        (out / "fusion.tsv").write_text("ID\tTWAS.Z\tTWAS.P\nX\t -0.5\t 0.617\n")

    monkeypatch.setattr("hga.backends.execute", fake)
    info = run(tmp_path, "twas")
    assert info["metrics"]["fusion"]["tested"] == 1
    assert verify(tmp_path, info["run_id"])["verified"]
    (tmp_path / "X.RDat").write_text("changed")
    assert not verify(tmp_path, info["run_id"])["verified"]


@pytest.mark.parametrize("p,z", [("1.1", "3"), ("NA", "NA"), ("0.1", "inf")])
def test_invalid_output(tmp_path, p, z):
    result = tmp_path / "output.csv"
    result.write_text(f"gene,zscore,pvalue\nX,{z},{p}\n")
    with pytest.raises(ValueError):
        twas._results(result, "spredixcan")


def test_twas_intents():
    assert match_tasks("fusion twas") == ["fusion"]
    assert match_tasks("s-predixcan") == ["spredixcan"]
    assert match_tasks("s-multixcan") == ["smultixcan"]
