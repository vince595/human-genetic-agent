import json
from math import comb
from typing import get_args

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from hga.agent import INTENTS, propose
from hga.demo import generate_burden
from hga.engine import run, verify
from hga.plan import TASKS, Task, plan
from hga.references import reference_plan


@pytest.fixture
def root(tmp_path):
    generate_burden(tmp_path)
    return tmp_path


def configure(root, name="demo-burden", **changes):
    path = root / "studies" / f"{name}.json"
    config = json.loads(path.read_bytes())
    path.write_text(json.dumps(dict(config, **changes)), encoding="utf-8")


def table(root, info, name="burden.tsv"):
    return pd.read_csv((root / info["report"]).with_name(name), sep="\t").set_index("SET")


def test_action_contract(root):
    assert set(get_args(Task)) == set(TASKS) == set(INTENTS)
    for query in ["rare variant burden", "基因负荷检验", "做Burden分析"]:
        assert propose(root, "demo-burden", query)["steps"] == ["burden"]
        refs = reference_plan(root, study_id="demo-burden", question=query)
        assert not refs["transfers"]
        assert {r["input"] for r in refs["requirements"] if r["kind"] == "study"} == {
            "variant_sets", "dosage", "covariates", "burden_pheno"
        }
    for query in ["不做负荷分析", "skip burden", "burden + SKAT-O", "病例对照负荷分析"]:
        with pytest.raises(ValueError):
            propose(root, "demo-burden", query)
    configure(root, variant_sets="../sets.tsv")
    assert not plan(root, "demo-burden")[0]["ready"]


def test_full_design_and_replay(root):
    info = run(root, "demo-burden")
    assert verify(root, info["run_id"])["verified"]
    results = table(root, info)
    data = root / "demo-burden-data"
    g = pd.read_csv(data / "dosage.tsv", sep="\t").iloc[:, 5:]
    y = pd.read_csv(data / "pheno.tsv", sep="\t", index_col=0).loc[g.columns, "Y"].values
    cov = pd.read_csv(data / "cov.tsv", sep="\t").PC1
    for name, start in [("A", 0), ("B", 3)]:
        x = np.column_stack((np.ones(len(y)), cov, g.iloc[start:start + 3].sum(axis=0)))
        beta = np.linalg.lstsq(x, y, rcond=None)[0]
        df = len(y) - 3
        se = np.sqrt(np.linalg.inv(x.T @ x)[-1, -1] * np.sum((y - x @ beta)**2) / df)
        row = results.loc[name]
        assert row.BETA == pytest.approx(beta[-1])
        assert row.SE == pytest.approx(se)
        assert row.P == pytest.approx(2 * stats.t.cdf(-abs(beta[-1] / se), df), abs=1e-14)
    assert results.loc["A", "Q_BH"] == pytest.approx(2 * results.loc["A", "P"])
    assert results.loc["B", "Q_BH"] == pytest.approx(results.loc["B", "P"])
    assert results.loc["common", "STATUS"] == "too_few_variants"
    assert pd.isna(results.loc["common", "Q_BH"])
    assert table(root, info, "burden_variants.tsv").loc["common", "STATUS"] == "above_max_eaf"
    with (data / "sets.tsv").open("a") as stream:
        stream.write("\n")
    assert verify(root, info["run_id"])["changes"] == ["inputs/variant_sets"]


def test_fisher_by_enumeration(root):
    info = run(root, "demo-burden-cc")
    row = table(root, info).loc["A"]
    assert (row.CASE_CARRIERS, row.CASE_NONCARRIERS, row.CTRL_CARRIERS, row.CTRL_NONCARRIERS) == (
        15, 77, 6, 302
    )
    assert row.OR == pytest.approx(15 * 302 / (6 * 77))
    masses = [comb(92, k) * comb(308, 21 - k) for k in range(22)]
    expected = sum(m for m in masses if m <= masses[15]) / sum(masses)
    assert row.P == pytest.approx(expected, abs=1e-14)
    configure(root, "demo-burden-cc", covariates="demo-burden-data/cov.tsv")
    assert not plan(root, "demo-burden-cc")[0]["ready"]


@pytest.mark.parametrize("file,old,new,error", [
    ("sets.tsv", "v0", "bad", "Unknown SNP"),
    ("sets.tsv", "v0", "v1", "duplicate SET"),
    ("sets.tsv", "A\tG", "G\tA", "Allele mismatch"),
    ("dosage.tsv", "\t101\t", "\t100\t", "one biallelic"),
    ("pheno-cc.tsv", "B003", "B004", "Sample IDs"),
    ("pheno-cc.tsv", "B003\t", "B003\t2", "both 0"),
    ("dosage.tsv", "G\t0", "G\t0.1", "hard calls"),
    ("dosage.tsv", "G\t0", "G\t-9", "dosage"),
])
def test_rejected_data(root, file, old, new, error):
    path = root / "demo-burden-data" / file
    path.write_text(path.read_text().replace(old, new, 1))
    with pytest.raises(RuntimeError, match=error):
        run(root, "demo-burden-cc")
    manifest = next(root.glob("runs/*/manifest.json"))
    assert json.loads(manifest.read_bytes())["status"] == "failed"
    assert not manifest.with_name("report.md").exists()


def test_no_tests_no_success(root):
    configure(root, burden_min_variants=4)
    with pytest.raises(RuntimeError, match="No testable sets"):
        run(root, "demo-burden")


def test_plink_dependency_consistent(root):
    configure(root, tasks=["burden", "plink"], dosage=None)
    public = plan(root, "demo-burden", ["burden"])[0]
    refs = reference_plan(root, study_id="demo-burden", tasks=["burden"])
    assert public["steps"] == refs["resolved_tasks"] == ["plink", "burden"]
    assert "Missing field bfile" in public["blockers"]
    assert "dosage" not in {r["input"] for r in refs["requirements"]}


def test_authorization_changes_and_duplicate_fields(root):
    info = run(root, "demo-burden")
    configure(root, tasks=["gwas"])
    assert verify(root, info["run_id"])["changes"] == ["configuration"]
    path = root / "studies/demo-burden.json"
    path.write_text('{"tasks":["gwas"],"tasks":["burden"]}')
    with pytest.raises(ValueError, match="Duplicate"):
        plan(root, "demo-burden")


def test_no_implicit_human_allele_alignment(root):
    refs = reference_plan(root, question="align human sequence")
    assert refs["resolved_tasks"] == ["human_align"]


def test_boundary_overlap_and_zero_cell(root):
    data = root / "demo-burden-data"
    # Two variants in one carrier count once. An overlapping set is independently tested.
    (data / "dosage.tsv").write_text(
        "SNP CHR POS EA NEA a b c d\nv1 1 10 A G 1 0 0 0\n"
        "v2 1 11 AT A 1 0 0 0\nv3 1 12 T A 0 0 0 0\n".replace(" ", "\t")
    )
    (data / "sets.tsv").write_text(
        "SET SNP EA NEA\nX v1 A G\nX v2 AT A\nY v2 AT A\nY v3 T A\n".replace(" ", "\t")
    )
    (data / "pheno-cc.tsv").write_text("IID,Y\na,1\nb,1\nc,0\nd,0\n")
    configure(root, "demo-burden-cc", burden_max_eaf=0.125)
    info = run(root, "demo-burden-cc")
    results = table(root, info)
    assert list(results.N_VARIANTS) == [2, 1]
    assert (results.CASE_CARRIERS == 1).all()
    assert np.isinf(results.OR).all()
    assert (results.P == 1).all()
    assert "monomorphic" in table(root, info, "burden_variants.tsv").STATUS.values
