import json
import os
import sys

import numpy as np
import pandas as pd
import pytest

from hga.demo import write_plink
from hga.engine import run, verify
from hga.plan import plan


def register(root, outcome="quant", covar=False):
    rng = np.random.default_rng(37)
    n, m = 240, 3500
    ids = [f"S{i:03d}" for i in range(n)]
    sample = pd.DataFrame({"FID": ids, "IID": ids})
    sample.to_csv(root / "K.grm.id", index=False, header=False, sep="\t")
    entries = [f"{i} {i} 1\n" + (f"{i} {i-1} 0.5\n" if i % 2 else "") for i in range(n)]
    (root / "K.grm.sp").write_text("".join(entries))
    y = rng.normal(size=n // 2).repeat(2) * 0.55 + rng.normal(size=n)
    sample.assign(y=y if outcome == "quant" else (y > 0).astype(int)).to_csv(
        root / "Y.txt", index=False, header=False, sep="\t"
    )
    variants = pd.DataFrame({"SNP": [f"sim{i}" for i in range(m)], "CHR": 1,
                             "POS": np.arange(m) * 1000 + 1, "EA": "A", "NEA": "G"})
    write_plink(root / "cohort", variants, ids, rng.binomial(2, 0.3, (m, n)))
    study = {"tasks": ["fastgwa"], "build": "GRCh38", "bfile": "cohort", "pheno": "Y.txt",
             "outcome_type": outcome, "fastgwa_grm": "K", "synthetic": True}
    if covar:
        sample.assign(pc=rng.normal(size=n)).to_csv(root / "pcs", index=False, header=False, sep="\t")
        study["qcovar"] = "pcs"
    (root / "studies").mkdir()
    (root / "studies/test.json").write_text(json.dumps(study))


@pytest.mark.parametrize("outcome", ["quant", "cc"])
def test_fastgwa(tmp_path, monkeypatch, outcome):
    register(tmp_path, outcome, covar=True)
    monkeypatch.setattr("hga.plan.executable", lambda _: sys.executable)

    def fake(cmd, out, label, commands):
        assert cmd[cmd.index("--qcovar") + 1] == str(tmp_path / "pcs")
        assert cmd[cmd.index("--grm-sparse") + 1] == str(tmp_path / "K")
        assert ("--fastGWA-mlm" if outcome == "quant" else "--fastGWA-mlm-binary") in cmd
        (out / "fastgwa.log").write_text("Performing fastGWA analysis")
        suffix = " CONVERGE\n1 sim1 1001 A G 240 0.3 NA NA NA 0" if outcome == "cc" else ""
        (out / "association.fastGWA").write_text(
            f"CHR SNP POS A1 A2 N AF1 BETA SE P{suffix}\n1 sim0 1 A G 240 0.3 0.1 0.05 0.0455"
            + (" 1" if outcome == "cc" else "") + "\n"
        )

    monkeypatch.setattr("hga.backends.execute", fake)
    info = run(tmp_path, "test")
    metrics = info["metrics"]["fastgwa"]
    assert metrics["tested"] == 1 and metrics["nonconverged"] == int(outcome == "cc")
    assert "EAF" in pd.read_csv((tmp_path / info["report"]).parent / "fastgwa.tsv", sep="\t")
    assert verify(tmp_path, info["run_id"])["verified"]


@pytest.mark.parametrize("error", ["Duplicate sparse", "Sparse GRM IDs", "0/1"])
def test_rejected_grm_or_phenotype(tmp_path, monkeypatch, error):
    register(tmp_path, "cc")
    monkeypatch.setattr("hga.plan.executable", lambda _: sys.executable)
    if error == "Duplicate sparse":
        with (tmp_path / "K.grm.sp").open("a") as f:
            f.write("0 1 0.5\n")
    elif error == "Sparse GRM IDs":
        (tmp_path / "K.grm.id").write_text("other other\n")
    else:
        pheno = tmp_path / "Y.txt"
        pheno.write_text(pheno.read_text().replace("\t0\n", "\t2\n"))
    with pytest.raises(RuntimeError, match=error):
        run(tmp_path, "test")
    (tmp_path / "K.grm.id").unlink()
    assert not plan(tmp_path, "test")[0]["ready"]


@pytest.mark.skipif(os.getenv("HGA_TEST_GCTA") != "1", reason="requires GCTA")
@pytest.mark.parametrize("outcome", ["quant", "cc"])
def test_real_fastgwa(tmp_path, outcome):
    register(tmp_path, outcome)
    info = run(tmp_path, "test")
    assert info["metrics"]["fastgwa"]["tested"] > 0
    assert verify(tmp_path, info["run_id"])["verified"]
