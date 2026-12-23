"""Synthetic MAGMA contract checks and an optional native smoke test."""

import json
import os
import sys
from pathlib import Path

import pandas as pd
import pytest

from hga import magma
from hga.agent import match_tasks
from hga.demo import generate
from hga.engine import run, verify
from hga.plan import plan


def prepare(root):
    generate(root)
    config = {
        "tasks": ["magma_sets", "magma_property"], "synthetic": True, "build": "GRCh38",
        "ld_build": "GRCh38", "ancestry": "SIM", "ld_ancestry": "SIM",
        "bfile": "demo-data/cohort", "summary": "demo-data/gwas.tsv",
        "magma_gene_loc": "gene.loc", "magma_sets": "sets", "magma_covar": "properties",
        "magma_condition": "MEAN",
    }
    (root / "studies/magma.json").write_text(json.dumps(config))
    gwas = pd.read_csv(root / "demo-data/gwas.tsv", sep="\t")
    with (root / "gene.loc").open("w") as handle:
        for i, row in gwas.iloc[::5].iterrows():
            print(f"G{i//5}", row.CHR, row.POS - 1, row.POS + 40001, "+", file=handle)
    (root / "sets").write_text(
        "UP " + " ".join(f"G{i}" for i in range(0, 200, 3)) + "\n"
        "DOWN " + " ".join(f"G{i}" for i in range(1, 200, 3)) + "\n"
    )
    (root / "properties").write_text(
        "GENE LIVER MEAN\n" + "".join(f"G{i} {i % 5} {i % 11}\n" for i in range(200))
    )
    return config


def test_magma_commands_and_outputs(tmp_path, monkeypatch):
    config = prepare(tmp_path)
    config["magma_window_kb"] = 10
    (tmp_path / "studies/magma.json").write_text(json.dumps(config))
    monkeypatch.setenv("HGA_MAGMA", sys.executable)
    assert plan(tmp_path, "magma", ["magma_property"])[0]["steps"] == [
        "gwas", "magma", "magma_property"
    ]

    def fake(cmd, out, label, commands):
        prefix = cmd[cmd.index("--out") + 1]
        if prefix == "annotation":
            assert "--annotate" in cmd and "window=10" in cmd
            (out / "annotation.genes.annot").write_text("G0 1:500 sim1\n")
        elif prefix == "magma":
            assert "synonyms=0" in cmd and "ncol=N" in cmd and "snp-wise=mean" in cmd
            assert len(pd.read_csv(out / "magma.pval", sep="\t")) == 1000
            (out / "magma.genes.raw").write_text("raw")
            (out / "magma.genes.out").write_text("GENE ZSTAT P\nG0 1.13 0.129\nG1 2.2 0.014\n")
        else:
            assert "--gene-results" in cmd and "abbreviate=0" in cmd
            if prefix == "magma_sets":
                assert "--set-annot" in cmd
                rows = "UP SET 67 -0.12 0.18 0.74\nDOWN SET 67 0.40 0.18 0.015\n"
            else:
                assert "--gene-covar" in cmd and "condition-hide=MEAN" in cmd
                rows = "LIVER COVAR 200 0.0055 0.063 0.93\n"
            (out / f"{prefix}.gsa.out").write_text(
                "# TOTAL_GENES = 200\nVARIABLE TYPE NGENES BETA SE P\n" + rows
            )

    monkeypatch.setattr("hga.backends.execute", fake)
    info = run(tmp_path, "magma")
    assert info["metrics"]["magma_sets"]["bh_lt_05"] == 1
    assert info["metrics"]["magma_property"]["tested"] == 1
    assert verify(tmp_path, info["run_id"])["verified"]


def test_magma_plan_errors(tmp_path, monkeypatch):
    monkeypatch.setenv("HGA_MAGMA", sys.executable)
    config = prepare(tmp_path)
    config.update(ld_ancestry="OTHER", magma_condition="missing")
    (tmp_path / "studies/magma.json").write_text(json.dumps(config))
    errors = plan(tmp_path, "magma")[0]["blockers"]
    assert any("ancestry" in e for e in errors) and any("magma_condition" in e for e in errors)
    (tmp_path / "gene.loc").write_text("G0 1 5000 0\n")
    assert any("headerless" in e for e in plan(tmp_path, "magma")[0]["blockers"])


@pytest.mark.parametrize("row", ["G1 0.9 1.1", "G1 inf 0.03", "G1 1 0.1\nG1 2 0.01", ""])
def test_magma_reject_bad_output(tmp_path, row):
    (tmp_path / "magma.genes.out").write_text("GENE ZSTAT P\n" + row)
    with pytest.raises(ValueError):
        magma._results(tmp_path, "magma")


def test_magma_intents():
    assert match_tasks("magma gene analysis") == ["magma"]
    assert match_tasks("megma 基因集") == ["magma_sets"]
    assert match_tasks("magma gene-property") == ["magma_property"]


@pytest.mark.skipif(not os.getenv("HGA_MAGMA"), reason="Set HGA_MAGMA for the native test")
def test_native_magma(tmp_path):
    prepare(tmp_path)
    info = run(tmp_path, "magma")
    assert info["metrics"]["magma"]["tested"] == 200
    assert info["metrics"]["magma_sets"]["tested"] == 2
    assert info["metrics"]["magma_property"]["tested"] == 1
    output = (tmp_path / Path(info["report"])).parent
    sets = pd.read_csv(output / "magma_sets.tsv", sep="\t").set_index("VARIABLE")
    assert sets.loc["DOWN", "P"] == pytest.approx(0.015271, rel=0.001)
    assert verify(tmp_path, info["run_id"])["verified"]
