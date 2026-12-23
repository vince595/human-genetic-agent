"""Trust boundary, actual subprocess execution, discovery and method selection."""

import json
import sys
from typing import get_args

import pytest

from hga.agent import catalog, match_tasks, propose
from hga.engine import run, verify
from hga.native import run_native
from hga.plan import TASKS, Study, Task, plan
from hga.references import reference_plan
from hga.reporting import CN
from hga.server import Request
from hga.upstream import INDEX


def setup_job(root, monkeypatch):
    (root / "studies").mkdir()
    (root / "table with spaces").write_text("local")
    driver = root / "driver.py"
    driver.write_text(
        "from pathlib import Path\nimport sys\n"
        "assert sys.argv[1] == '--whatever' and sys.argv[4] == 'a; b $ c'\n"
        "Path(sys.argv[3]).write_text(Path(sys.argv[2]).read_text() + ' ok')\n"
    )
    monkeypatch.setenv("HGA_SCANPY_SCRIPT", str(driver))
    monkeypatch.setenv("HGA_SCANPY_PYTHON", sys.executable)
    steps = [{"tool": "scanpy", "args": ["--whatever", x, y, "a; b $ c"], "outputs": [y]}
             for x, y in [("{data}", "first"), ("first", "last")]]
    study = dict(tasks=["upstream"], build="GRCh38", synthetic=True,
                 native_inputs={"data": {"path": "table with spaces"}}, native_steps=steps)
    path = root / "studies/job.json"
    path.write_text(json.dumps(study))
    return path, study


def test_run_local_recipe(tmp_path, monkeypatch):
    setup_job(tmp_path, monkeypatch)
    assert propose(tmp_path, "job", "scanpy --whatever")["ready"]
    assert reference_plan(tmp_path, study_id="job")["native_tools"] == {"scanpy": True}
    with pytest.raises(ValueError):
        propose(tmp_path, "job", "scanpy --different")
    assert "argv" not in json.dumps(catalog(tmp_path))
    assert "table with spaces" not in json.dumps(catalog(tmp_path))
    with pytest.raises(ValueError):
        Request(study="job", tasks=["upstream"], native_steps=[])
    result = run(tmp_path, "job")
    folder = tmp_path / "runs" / result["run_id"]
    assert (folder / "upstream/last").read_text() == "local ok ok"
    audit = json.loads((folder / "manifest.json").read_bytes())
    assert len(audit["commands"]) == 2
    assert all((folder / cmd["log"]).is_file() for cmd in audit["commands"])
    assert len(audit["executables"]) == 2
    assert verify(tmp_path, result["run_id"])["verified"]
    (tmp_path / "driver.py").write_text("changed")
    assert "executables/native.scanpy.1" in verify(tmp_path, result["run_id"])["changes"]


def test_native_missing_output_fails(tmp_path, monkeypatch):
    path, data = setup_job(tmp_path, monkeypatch)
    data["native_steps"][0]["outputs"] = ["invented.tsv"]
    path.write_text(json.dumps(data))
    with pytest.raises(RuntimeError, match="declared output"):
        run(tmp_path, "job")


@pytest.mark.parametrize("option,value", [
    ("tool", "shell"), ("args", ["../escape"]), ("args", ["--out=/tmp/test"]),
    ("outputs", ["x/../y"]), ("outputs", [""]), ("outputs", ["/escape"]),
])
def test_native_rejects_bad_steps(tmp_path, monkeypatch, option, value):
    path, data = setup_job(tmp_path, monkeypatch)
    data["native_steps"][0][option] = value
    with pytest.raises(ValueError):
        Study.model_validate(data)


def test_native_preflight(tmp_path, monkeypatch):
    path, data = setup_job(tmp_path, monkeypatch)
    monkeypatch.delenv("HGA_SCANPY_SCRIPT")
    data["native_inputs"]["data"] = {"path": "../escape"}
    data["native_steps"][1]["args"].append("{missing}")
    path.write_text(json.dumps(data))
    blockers = str(plan(tmp_path, "job")[0]["blockers"])
    assert "native input" in blockers and "placeholder" in blockers and "HGA_SCANPY_SCRIPT" in blockers


@pytest.mark.parametrize("tool,flags", [
    ("gcta", ["--fastGWA-mlm", "--grm-sparse", "panel", "--pheno", "a b"]),
    ("gctb", ["--gwfm", "RC", "--ldm-eigen", "ld", "--annot", "annotations"]),
    ("gctb", ["--make-block-ldm", "--block-info", "blocks"]),
    ("plink2", ["--pca", "approx"]), ("magma", ["--annotate", "window=35,10"]),
    ("metal", ["my script.txt"]), ("scdrs", ["munge-gs", "--help"]),
])
def test_pass_through(monkeypatch, tool, flags):
    from hga import native
    monkeypatch.delenv("HGA_LINUX_HOME", raising=False)
    monkeypatch.delenv("HGA_SCDRS_PYTHON", raising=False)
    monkeypatch.setattr(native, "executable", lambda k: k)
    monkeypatch.setattr(native.subprocess, "call", lambda args, **kw: args)
    result = run_native(tool, ["--", *flags])
    assert result == ["gcta64" if tool == "gcta" else tool, *flags]


def test_discovery_and_order(tmp_path):
    assert set(TASKS) == set(get_args(Task)) == set(CN)
    assert set(catalog(tmp_path)["upstream"]) == set(INDEX)
    for i, (key, (_, prereqs, required)) in enumerate(TASKS.items()):
        assert set(prereqs) <= set(list(TASKS)[:i])
        assert set(required) <= set(Study.model_fields)
        assert match_tasks(key) == [key]


@pytest.mark.parametrize("question,expected", [
    ("GCTB BayesNS", "bayes"), ("GCTB SBayesS", "sbayes"),
    ("GCTB SBayesR PRS", "prs_sbayesr"), ("GCTB SBayesRC PRS", "prs_sbayesrc"),
    ("PRS-CS 评分", "prs_cs"), ("PLINK2 --score", "prs_score"),
    ("GWAS meta-analysis", "meta_ivw"), ("GWAS meta METAL", "metal"),
    ("PLINK meta-analysis", "plink_meta"), ("Megma 基因集富集", "magma_sets"),
    ("MAGMA gene property", "magma_property"), ("S-PrediXcan TWAS", "spredixcan"),
])
def test_method_selection(question, expected):
    assert match_tasks(question) == [expected]


def test_ambiguous_request():
    assert match_tasks("TWAS", ["gwas", "fusion"]) == ["fusion"]
    with pytest.raises(ValueError, match="Specify FUSION"):
        match_tasks("TWAS", ["fusion", "spredixcan"])

def test_native_directories_and_model_mismatch(tmp_path, monkeypatch):
    path, data = setup_job(tmp_path, monkeypatch)
    (tmp_path / "panel").mkdir()
    (tmp_path / "panel/ld.bin").write_bytes(b"ld")
    data["native_inputs"] = {"panel": {"path": "panel", "members": ["ld.bin"]}}
    data["native_steps"] = [{"tool": "gctb", "args": ["--sbayes", "R", "--ldm-eigen", "{panel}"],
                              "outputs": ["fit.snpRes"]}]
    monkeypatch.setenv("HGA_GCTB", sys.executable)
    path.write_text(json.dumps(data))
    assert propose(tmp_path, "job", "gctb --sbayes R")["ready"]
    assert "native.panel/ld.bin" in plan(tmp_path, "job")[2]
    for q in ["GCTB --sbayes RC", "GCTB SBayesS", "GCTA fastGWA"]:
        with pytest.raises(ValueError):
            propose(tmp_path, "job", q)
    (tmp_path / "panel/ld.bin").unlink()
    assert not plan(tmp_path, "job")[0]["ready"]


def test_no_native_tool_left_undocumented():
    from pathlib import Path
    index = (Path(__file__).resolve().parents[1] / "docs/UPSTREAM.md").read_text(encoding="utf8")
    for tool in INDEX:
        assert tool in index
