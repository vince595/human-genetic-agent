import json
import os
import sys

import pytest

from hga.demo import generate
from hga.engine import run, verify
from hga.plan import plan


def register(root, mode, ids=None):
    generate(root)
    spec = json.loads((root / "studies/demo-gcta.json").read_text())
    spec.update(tasks=["cojo"], cojo_mode=mode, cojo_collinear=0.8)
    if mode == "select":
        spec["cojo_p"] = 1e-6
    if ids is not None:
        (root / "leads.txt").write_text(ids)
        spec["cojo_snps"] = "leads.txt"
    (root / "studies/test.json").write_text(json.dumps(spec))


@pytest.mark.parametrize("mode", ["select", "joint", "conditional"])
def test_cojo_modes(tmp_path, monkeypatch, mode):
    register(tmp_path, mode, None if mode == "select" else "sim80\nsim340\n")
    monkeypatch.setattr("hga.plan.executable", lambda _: sys.executable)

    def fake(cmd, out, label, commands):
        assert cmd[cmd.index("--cojo-collinear") + 1] == "0.8"
        assert cmd[cmd.index("--cojo-file") + 1] == "gwas.ma"
        leads = str(tmp_path / "leads.txt")
        if mode == "conditional":
            assert cmd[cmd.index("--cojo-cond") + 1] == leads
            assert "--cojo-slct" not in cmd and "--cojo-p" not in cmd
            (out / "cojo.given.cojo").write_text("SNP\nsim80\nsim340\n")
            (out / "cojo.cma.cojo").write_text(
                "SNP bC bC_se pC\nsim81 0.1 0.05 0.0455\nsim82 NA NA NA\n"
            )
        else:
            if mode == "select":
                assert "--cojo-slct" in cmd and float(cmd[cmd.index("--cojo-p") + 1]) == 1e-6
            else:
                assert "--cojo-joint" in cmd and cmd[cmd.index("--extract") + 1] == leads
                assert "--cojo-p" not in cmd
            (out / "cojo.jma.cojo").write_text(
                "SNP bJ bJ_se pJ\nsim80 0.1 0.01 1e-20\nsim340 -0.2 0.03 2e-11\n"
            )

    monkeypatch.setattr("hga.backends.execute", fake)
    info = run(tmp_path, "test")
    stats = info["metrics"]["cojo"]
    assert stats["mode"] == mode
    assert stats["tested"] == (1 if mode == "conditional" else 2)
    assert stats["unestimated"] == int(mode == "conditional")
    assert verify(tmp_path, info["run_id"])["verified"]
    if mode != "select":
        (tmp_path / "leads.txt").write_text("sim80\n")
        assert "inputs/cojo_snps" in verify(tmp_path, info["run_id"])["changes"]


@pytest.mark.parametrize("ids,reason", [
    ("sim80\nsim80\n", "one unique"), ("sim80\nmissing\n", "both GWAS and LD"),
    ("sim80 1\n", "one unique"), (None, "fewer SNPs"),
])
def test_invalid_joint_request(tmp_path, monkeypatch, ids, reason):
    register(tmp_path, "joint", ids)
    monkeypatch.setattr("hga.plan.executable", lambda _: sys.executable)
    with pytest.raises(RuntimeError, match=reason):
        run(tmp_path, "test")


def test_conditioning_set_is_required_and_checked(tmp_path, monkeypatch):
    register(tmp_path, "conditional")
    monkeypatch.setattr("hga.plan.executable", lambda _: sys.executable)
    assert "Missing field cojo_snps" in plan(tmp_path, "test")[0]["blockers"]
    spec = tmp_path / "studies/test.json"
    spec.write_text(json.dumps({**json.loads(spec.read_text()), "cojo_snps": "ids.txt"}))
    (tmp_path / "ids.txt").write_text("sim80\nsim340\n")

    def fake(cmd, out, label, commands):
        (out / "cojo.given.cojo").write_text("SNP\nsim80\n")
        (out / "cojo.cma.cojo").write_text("SNP bC bC_se pC\nsim81 0.1 0.05 0.0455\n")

    monkeypatch.setattr("hga.backends.execute", fake)
    with pytest.raises(RuntimeError, match="condition on the requested"):
        run(tmp_path, "test")


def test_no_selected_snps(tmp_path, monkeypatch):
    register(tmp_path, "select")
    monkeypatch.setattr("hga.plan.executable", lambda _: sys.executable)

    def fake(cmd, out, label, commands):
        (out / f"{label}.log").write_text("No SNPs have been selected.\n")

    monkeypatch.setattr("hga.backends.execute", fake)
    stats = run(tmp_path, "test")["metrics"]["cojo"]
    assert stats["output_rows"] == 0 and stats["min_p"] is None


@pytest.mark.skipif(os.getenv("HGA_TEST_GCTA") != "1", reason="requires GCTA")
@pytest.mark.parametrize("mode", ["select", "joint", "conditional"])
def test_real_cojo(tmp_path, mode):
    register(tmp_path, mode, None if mode == "select" else "sim80\nsim340\n")
    info = run(tmp_path, "test")
    stats = info["metrics"]["cojo"]
    assert stats["tested"] >= 1
    if mode != "select":
        assert stats["specified_snps"] == 2
    assert verify(tmp_path, info["run_id"])["verified"]
