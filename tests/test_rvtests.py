import gzip
import json
import os
from pathlib import Path

import pandas as pd
import pytest

from hga import rvtests
from hga.agent import propose
from hga.demo import generate_burden
from hga.engine import run, verify
from hga.plan import plan


def register(root, test="exactCMC", outcome="cc"):
    suffix = "-cc" if outcome == "cc" else ""
    config = dict(
        synthetic=True, tasks=["rvtests"], build="GRCh38", outcome_type=outcome,
        rvtests_test=test, rvtests_vcf="calls.vcf.gz", rvtests_sets="regions.set",
        burden_pheno=f"demo-burden-data/pheno{suffix}.tsv",
    )
    if test != "exactCMC":
        config["covariates"] = "demo-burden-data/cov.tsv"
    (root / "studies/rv.json").write_text(json.dumps(config))
    (root / "regions.set").write_text("A 1:100-102\nB 1:103-105\ncommon 1:106-106\n")


def make_vcf(root):
    generate_burden(root)
    register(root)
    dosage = pd.read_csv(root / "demo-burden-data/dosage.tsv", sep="\t")
    vcf = root / "calls.vcf"
    with vcf.open("w", newline="\n") as stream:
        print("##fileformat=VCFv4.2\n##contig=<ID=1>", file=stream)
        print('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', file=stream)
        print("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT",
              *dosage.columns[5:], sep="\t", file=stream)
        for snp, chrom, pos, ea, nea, *calls in dosage.itertuples(index=False, name=None):
            print(chrom, pos, snp, nea, ea, ".", "PASS", ".", "GT",
                  *(["0/0", "0/1", "1/1"][i] for i in calls), sep="\t", file=stream)
    return vcf


@pytest.fixture
def mock_root(tmp_path, monkeypatch):
    vcf = make_vcf(tmp_path)
    (tmp_path / "calls.vcf.gz").write_bytes(gzip.compress(vcf.read_bytes()))
    monkeypatch.setattr("hga.plan.executable", lambda _: str(Path(__file__).resolve()))
    return tmp_path


def test_preflight_and_method(mock_root):
    check = propose(mock_root, "rv", "RVTESTS burden exactCMC")
    assert check["steps"] == ["rvtests"]
    assert any("rvtests_vcf.tbi" in reason for reason in check["blockers"])
    with pytest.raises(ValueError, match="method"):
        propose(mock_root, "rv", "RVTESTS burden Zeggini")
    register(mock_root, outcome="quant")
    assert any("exactCMC" in reason for reason in plan(mock_root, "rv")[0]["blockers"])


@pytest.mark.parametrize("n,p,expected", [(399, "0.1", "sample loss"), (400, "1.4", "P values"),
                                            (400, "NA", "P values"), (400, "0.021", None)])
def test_output_validation(mock_root, monkeypatch, n, p, expected):
    (mock_root / "calls.vcf.gz.tbi").write_bytes(b"mock")

    def fake(command, out, label, commands):
        assert "--noweb" in command and "exactCMC" in command
        assert set(pd.read_csv(out / "rv.ped", sep="\t", header=None)[5]) == {1, 2}
        (out / "rv.CMCFisherExact.assoc").write_text(
            "Range\tRANGE\tN_INFORMATIVE\tNumVar\tNumPolyVar\tPvalueTwoSide\n"
            f"A\t1:100-102\t{n}\t3\t3\t{p}\n"
        )

    monkeypatch.setattr(rvtests, "execute", fake)
    if expected:
        with pytest.raises(RuntimeError, match=expected):
            run(mock_root, "rv")
    else:
        info = run(mock_root, "rv")
        assert info["metrics"]["rvtests"]["skipped_sets"] == 2
        assert verify(mock_root, info["run_id"])["verified"]
        (mock_root / "calls.vcf.gz.tbi").write_bytes(b"changed")
        assert verify(mock_root, info["run_id"])["changes"] == ["inputs/rvtests_vcf.tbi"]
    assert not list(mock_root.glob("runs/*/rv.ped"))


@pytest.mark.skipif(os.getenv("HGA_RVTESTS_INTEGRATION") != "1", reason="Opt-in RVTESTS integration")
def test_real_rvtests(tmp_path):
    import pysam

    vcf = make_vcf(tmp_path)
    pysam.tabix_index(str(vcf), preset="vcf")
    native = run(tmp_path, "demo-burden-cc")
    gold = pd.read_csv((tmp_path / native["report"]).with_name("burden.tsv"), sep="\t").set_index("SET")
    for method, outcome in [("exactCMC", "cc"), ("cmc", "cc"), ("zeggini", "cc"),
                            ("cmc", "quant"), ("zeggini", "quant"),
                            ("skat", "cc"), ("skat", "quant"), ("skato", "cc"), ("skato", "quant")]:
        register(tmp_path, method, outcome)
        info = run(tmp_path, "rv")
        assert verify(tmp_path, info["run_id"])["verified"]
        result = pd.read_csv((tmp_path / info["report"]).with_name("rvtests.tsv"), sep="\t")
        assert result.STATUS.tolist() == ["tested", "tested", "not_returned"]
        assert (result.N_INFORMATIVE.dropna() == 400).all()
        if method == "exactCMC":
            for name in ("A", "B"):
                assert result.set_index("SET").at[name, "P"] == pytest.approx(
                    gold.at[name, "P"], rel=5e-6, abs=0
                )
