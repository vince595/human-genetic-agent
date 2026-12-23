"""File contracts for MAGMA -> human gene sets -> scDRS."""

import json
import sys

import pandas as pd
import pytest

from hga import population
from hga.demo import generate
from hga.engine import run, verify
from hga.plan import Study, plan
from hga.references import reference_plan


def test_scdrs_consumes_registered_magma(tmp_path, monkeypatch):
    generate(tmp_path)
    monkeypatch.setenv("HGA_MAGMA", sys.executable)
    monkeypatch.setenv("HGA_SCDRS", sys.executable)
    cfg = dict(tasks=["magma", "scdrs"], build="GRCh38", ancestry="SIM", ld_build="GRCh38",
               ld_ancestry="SIM", bfile="demo-data/cohort", summary="demo-data/gwas.tsv",
               magma_gene_loc="loc", h5ad="cells.h5ad", scdrs_source="magma", scdrs_map="map.tsv",
               scdrs_trait="Trait", scdrs_corr="age", scdrs_group="type", scdrs_gene=True,
               synthetic=True)
    (tmp_path / "loc").write_text("1 1 100 200 +\n")
    (tmp_path / "cells.h5ad").write_text("fixture")
    (tmp_path / "map.tsv").write_text("GENE\tSYMBOL\n" +
                                       "".join(f"{i}\tG{i}\n" for i in range(12)))
    study = tmp_path / "studies/shared.json"
    study.write_text(json.dumps(cfg))
    assert plan(tmp_path, "shared", ["scdrs"])[0]["steps"] == ["gwas", "magma", "scdrs"]
    req = reference_plan(tmp_path, study_id="shared", tasks=["scdrs"])["requirements"]
    assert {r["input"] for r in req} >= {"summary", "h5ad", "scdrs_map"}
    assert all(r["input"] != "scdrs_gs" for r in req)

    def fake(cmd, out, label, commands):
        if label == "magma_annotate_process":
            (out / "annotation.genes.annot").write_text("genes")
        elif label == "magma_process":
            (out / "magma.genes.raw").write_text("raw")
            (out / "magma.genes.out").write_text("GENE ZSTAT P\n" +
                                                "".join(f"{i} 2 .023\n" for i in range(14)))
        elif label == "scdrs_munge":
            assert "munge-gs" in cmd and "--zscore-file" in cmd
            genes = pd.read_csv(out / "gene_stats.tsv", sep="\t")
            assert list(genes) == ["GENE", "Trait"] and len(genes) == 12
            (out / "derived.gs").write_text("TRAIT\tGENESET\nTrait\t" + ",".join(genes.GENE) + "\n")
        elif label == "scdrs_score":
            assert cmd[cmd.index("--flag-return-ctrl-norm-score") + 1] == "True"
            pd.DataFrame({"norm_score": [1, 2], "pval": [.08, .02]}).to_csv(
                out / "scores/Trait.score.gz", sep="\t")
        else:
            assert set(cmd) >= {"perform-downstream", "--group-analysis", "--gene-analysis", "--corr-analysis"}
            (out / "scores/Trait.scdrs_cell_corr").write_text("id\tcorr_mcp\nage\t0.2\n")
            (out / "scores/Trait.scdrs_gene").write_text("id\tCORR\nG0\t-0.3\n")
            (out / "scores/Trait.scdrs_group.type").write_text("id\tn_cell\tassoc_mcp\nB\t2\t.8\n")

    monkeypatch.setattr("hga.backends.execute", fake)
    monkeypatch.setattr(population, "execute", fake)
    result = run(tmp_path, "shared", ["scdrs"])
    metrics = result["metrics"]["scdrs"]
    assert metrics["cells"] == 2 and metrics["unmapped_genes"] == 2
    assert verify(tmp_path, result["run_id"])["verified"]
    cfg["tasks"] = ["scdrs"]
    study.write_text(json.dumps(cfg))
    assert not plan(tmp_path, "shared")[0]["ready"]


@pytest.mark.parametrize("source", ["pval", "zscore"])
def test_invalid_stats(tmp_path, source):
    path = tmp_path / "stats.tsv"
    path.write_text("GENE\tBMI\n" + "".join(f"G{i}\tinf\n" for i in range(10)))
    study = Study(tasks=["scdrs"], scdrs_source=source)
    with pytest.raises(ValueError, match="gene statistics"):
        population._gene_set({"scdrs_stats": path}, study, [], tmp_path, [])
