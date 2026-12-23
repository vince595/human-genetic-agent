"""Test GCTB model selection, file checks and posterior parsing without MCMC."""

import json
import sys

import pytest

from hga import backends
from hga.demo import generate
from hga.engine import run, verify
from hga.plan import plan


@pytest.fixture
def study(tmp_path, monkeypatch):
    generate(tmp_path)
    monkeypatch.setenv("HGA_GCTB", sys.executable)
    for ext in ("info", "bin"):
        (tmp_path / ("ld.ldm.sparse." + ext)).write_text("LD fixture")

    def register(model, **kwargs):
        config = {"tasks": ["bayes"], "build": "GRCh38", "synthetic": True, "gctb_model": model}
        if model.startswith("S"):
            config.update(
                tasks=["sbayes"],
                ldm="ld.ldm.sparse",
                summary="demo-data/gwas.tsv",
                ancestry="SIM",
                ld_ancestry="SIM",
                ld_build="GRCh38",
            )
        else:
            config.update(
                bfile="demo-data/cohort", pheno="demo-data/phenotype.txt", outcome_type="quant"
            )
        (tmp_path / "studies/b.json").write_text(json.dumps({**config, **kwargs}))

    return register


@pytest.mark.parametrize(
    "model",
    [
        "BayesB",
        "BayesC",
        "BayesS",
        "BayesN",
        "BayesNS",
        "BayesR",
        "SBayesC",
        "SBayesS",
        "SBayesR",
    ],
)
def test_models(model, tmp_path, study, monkeypatch):
    overrides = {}
    if model.endswith("R"):
        overrides.update(gctb_pi=[0.95, 0.03, 0.01, 0.01], gctb_gamma=[0, 0.01, 0.1, 1])
    if model == "BayesN":
        overrides.update(gctb_window_mb=0.2)
    if model == "BayesS":
        cov = tmp_path / "cov"
        cov.write_text("".join(f"S{i:03d} S{i:03d} {i}\n" for i in range(240)))
        overrides.update(qcovar="cov")
    study(model, **overrides)
    task = "sbayes" if model.startswith("S") else "bayes"

    def fit(argv, out, label, commands):
        assert argv[1:3] == ["--" + task, model.split("Bayes")[1]]
        if task == "sbayes":
            assert "--ldm" in argv and "gwas.ma" in argv and "--pheno" not in argv
        else:
            assert "--pheno" in argv and "--bfile" in argv and "--ldm" not in argv
        if model.startswith("BayesN"):
            assert argv[argv.index("--wind") + 1] == ("0.2" if model == "BayesN" else "1.0")
        if model.endswith("R"):
            assert argv[argv.index("--pi") + 1] == "0.95,0.03,0.01,0.01"
        if model == "BayesS":
            assert argv[argv.index("--covar") + 1] == str(cov)
        assert argv[-2:] == ["--out", task]
        (out / (task + ".parRes")).write_text("parameters")
        (out / (task + ".snpRes")).write_text(
            "Index Name Chrom Position A1 A2 A1Frq A1Effect SE PIP\n"
            "1 sim0 1 10000 A G .5 .2 .1 .7\n"
        )

    monkeypatch.setattr(backends, "execute", fit)
    result = run(tmp_path, "b")
    assert result["metrics"][task]["model"] == model
    assert result["metrics"][task]["output_rows"] == 1
    assert verify(tmp_path, result["run_id"])["verified"]


@pytest.mark.parametrize(
    "model,opts,match",
    [
        ("BayesB", {"outcome_type": "cc"}, "quant"),
        ("BayesS", {"gctb_window_mb": 0.2}, "window_mb"),
        ("SBayesS", {"ld_build": "GRCh37"}, "LD build"),
        ("SBayesC", {"ldm": "reference"}, "LD prefix"),
        ("BayesR", {"gctb_pi": [0.2, 0.5], "gctb_gamma": [0, 1]}, "equal-length"),
        ("BayesR", {"gctb_gamma": [0, 1]}, "equal-length"),
        ("BayesN", {"gctb_pi": [0.2, 0.8]}, "mixture"),
        ("BayesN", {"burn_in": 10000}, "burn_in"),
        ("BayesR", {"tasks": ["sbayes"]}, "sbayes requires"),
    ],
)
def test_bad_model_config(tmp_path, study, model, opts, match):
    study(model, **opts)
    public, *_ = plan(tmp_path, "b")
    assert not public["ready"] and any(match in e for e in public["blockers"])


def test_invalid_posterior(tmp_path, study, monkeypatch):
    study("BayesC")

    def fit(argv, out, label, commands):
        (out / "bayes.parRes").write_text("parameters")
        (out / "bayes.snpRes").write_text("Name A1 A2 A1Effect PIP\nsim0 A G .2 1.5\n")

    monkeypatch.setattr(backends, "execute", fit)
    with pytest.raises(RuntimeError, match="Invalid GCTB posterior"):
        run(tmp_path, "b")
