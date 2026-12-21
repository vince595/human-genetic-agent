import sys

import pytest

from hga import bench, cli


def test_bench_cli_returns_nonzero_when_check_fails(monkeypatch, tmp_path, capsys):
    monkeypatch.setattr(bench, "benchmark", lambda root, suite: {"passed": 0, "total": 1})
    monkeypatch.setattr(sys, "argv", ["hga", "--root", str(tmp_path), "bench"])
    assert cli.main() == 2
    assert '"total": 1' in capsys.readouterr().out


def test_failed_bench_download_retains_diagnostics(monkeypatch, tmp_path):
    def unavailable(root, suite):
        raise ValueError("test cache unavailable")

    monkeypatch.setattr(bench, "public_inputs", unavailable)
    with pytest.raises(ValueError, match="test cache unavailable"):
        bench.benchmark(tmp_path, "geuvadis")
    import json
    [audit] = list(tmp_path.glob("benchmarks/*/benchmark.json"))
    model = json.loads(audit.read_bytes())
    assert model["passed"] == 0 and model["total"] == 1
    assert not model["checks"][0]["pass"]
    assert audit.with_name("failure.txt").read_text(encoding="utf-8") == "test cache unavailable"


def test_native_tensorqtl_rejects_wrong_reference(monkeypatch, tmp_path):
    import numpy as np
    import pandas as pd
    from hga import molecular
    torch = pytest.importorskip("torch")
    pytest.importorskip("tensorqtl")
    from tensorqtl import cis

    variants = pd.DataFrame({"SNP": ["v"]})
    features = pd.DataFrame({"FEATURE": ["f"]})
    monkeypatch.setattr(molecular, "qtl_inputs", lambda _: (
        variants, features, list("abcd"), np.ones((4, 1)),
        np.array([[0.0, 1.0, 2.0, 0.0]]), np.array([[0.0, 2.0, 1.0, 0.0]]),
    ))
    monkeypatch.setattr(cis, "calculate_cis_nominal", lambda *a, **kw: (
        torch.tensor([2.0]), torch.tensor([2.0]), torch.tensor([0.5]),
    ))
    nominal = pd.DataFrame({"FEATURE": ["f"], "SNP": ["v"], "BETA": [1.0],
                            "SE": [0.5], "P": [0.18]})
    with pytest.raises(ValueError, match="tensorQTL estimates outside tolerance"):
        molecular.compare_tensor({}, nominal, tmp_path)
    assert (tmp_path / "tensorqtl.tsv").is_file()

def test_independent_molecular_reference():
    import numpy as np
    from hga.benchmark_reference import quantitative_coloc_posteriors, smr_delta

    fixture = __import__("pandas").DataFrame({
        "QTL_BETA_ON_GWAS_EA": [0.0, 0.0],
        "SE_QTL": [0.15, 0.15], "SD_Y": [1.0, 1.0],
        "BETA_GWAS": [0.0, 0.0], "SE_GWAS": [0.15, 0.15],
    })
    # Every variant-wise BF is 1/sqrt(2); H3 and H4 each have two terms.
    expected = np.array([1., 2e-4 / np.sqrt(2), 2e-4 / np.sqrt(2), 1e-8, 1e-5])
    np.testing.assert_allclose(quantitative_coloc_posteriors(fixture, 1.), expected / sum(expected))
    b, se, p = smr_delta(.6, .05, .8, .1)
    assert b == pytest.approx(.75)
    assert se == pytest.approx(np.hypot(.05 / .8, .6 * .1 / .8**2))
    assert 0 < p < 1

def test_bootstrap_runs_two_isolated_containers(monkeypatch, tmp_path):
    import start

    monkeypatch.setattr(start, "__file__", str(tmp_path / "start.py"))
    monkeypatch.setattr(start.sys, "argv", ["start.py", "full"])
    monkeypatch.setattr(start.shutil, "which", lambda _: "fake-docker")
    calls = []
    def call(argv, **kwargs):
        calls.append((argv, kwargs["cwd"]))
        return 2 if argv[-1] == "hga" else 0
    monkeypatch.setattr(start.subprocess, "call", call)
    assert start.main() == 2
    assert [argv[-1] for argv, _ in calls] == ["hga", "hga-pbmc"]
    assert all(cwd == tmp_path for _, cwd in calls)
