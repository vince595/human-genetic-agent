import json

import numpy as np
import pandas as pd
import pytest
from scipy.optimize import brentq

from hga.agent import match_tasks, propose
from hga.demo import generate
from hga.engine import run, verify
from hga.meta import _random_block
from hga.plan import plan
from hga.references import reference_plan


@pytest.mark.parametrize("method", ["dl", "pm"])
def test_random_effects_against_scalar_reference(method):
    # Unequal SEs and study coverage, with and without detectable heterogeneity.
    rng = np.random.default_rng(7121)
    y = rng.normal(0.1, 0.4, size=(100, 12))
    variance = rng.uniform(0.02, 0.2, size=y.shape)**2
    y[0] = 0.2
    expected, qs, dfs = [], [], []
    for i in range(len(y)):
        n = 2 + i % 11
        y[i, n:], variance[i, n:] = 0, np.inf
        effect, var = y[i, :n], variance[i, :n]

        def stats(tau2):
            w = 1 / (var + tau2)
            mean = np.average(effect, weights=w)
            return mean, 1/np.sqrt(w.sum()), np.dot(w, (effect - mean)**2)

        q = stats(0)[2]
        qs.append(q)
        dfs.append(n - 1)
        w = 1 / var
        if method == "dl":
            tau = max(0, (q - n + 1) / (w.sum() - np.dot(w, w)/w.sum()))
        else:
            tau = brentq(lambda t: stats(t)[2] - n + 1, 0, 10, xtol=1e-15) if q > n-1 else 0
        expected.append([*stats(tau)[:2], tau])
    actual = _random_block(y, variance, np.array(dfs), np.array(qs), method)
    np.testing.assert_allclose(actual, expected, rtol=1e-10, atol=1e-12)
    assert actual[0, 2] == 0


@pytest.mark.parametrize("method,expected", [
    ("dl", [.17152998240436446, .1683649436364277, .06258620689655171]),
    ("pm", [.17903363107422354, .20013511550257027, .09722359056905719]),
])
def test_random_and_followup(tmp_path, method, expected):
    # Reference values from statsmodels 0.15 combine_effects with tolerance 1e-12.
    folders = tmp_path / "studies"
    folders.mkdir()
    names = []
    for i, row in enumerate(["A C .2 .1 .1", "C A .8 -.6 .2", "A C .2 -.1 .15"]):
        names.append(f"cohort{i}.tsv")
        data = "SNP CHR POS EA NEA EAF BETA SE P N\nrs1 1 20 " + row + " .5 300\n"
        (tmp_path / names[-1]).write_text(data.replace(" ", "\t"))
    spec = dict(tasks=["meta_random", "gwas"], build="GRCh38", meta_studies=names,
                meta_overlap="independent", meta_tau=method, summary_from="meta_random",
                outcome_type="cc", synthetic=True)
    (folders / "m.json").write_text(json.dumps(spec))
    assert propose(tmp_path, "m", "GWAS meta 随机效应")["steps"] == ["meta_random"]
    info = run(tmp_path, "m", ["gwas"])
    assert info["steps"] == ["meta_random", "gwas"]
    folder = (tmp_path / info["report"]).parent
    values = pd.read_csv(folder / "meta_random.tsv", sep="\t").iloc[0]
    np.testing.assert_allclose([values.BETA, values.SE, values.TAU2], expected)
    assert values.K == 3 and values.N == 900 and values.TAU_METHOD == method
    assert values.CI_LOWER < values.BETA < values.CI_UPPER
    assert pd.read_csv(folder / "gwas.tsv", sep="\t").BETA[0] == pytest.approx(expected[0])
    assert verify(tmp_path, info["run_id"])["verified"]


def test_explicit_dependencies(tmp_path):
    generate(tmp_path)
    assert match_tasks("GWAS fixed effects meta-analysis") == ["meta_ivw"]
    assert match_tasks("GWAS meta 随机效应") == ["meta_random"]
    assert match_tasks("PLINK meta-analysis random effects") == ["plink_meta"]
    with pytest.raises(ValueError):
        match_tasks("METAL random effects")
    r = reference_plan(tmp_path, study_id="demo-meta", tasks=["gwas"])
    assert r["resolved_tasks"] == ["meta_ivw", "gwas"]
    assert "summary" not in {item["input"] for item in r["requirements"]}
    f = tmp_path / "studies/demo-meta.json"
    spec = json.loads(f.read_bytes())
    for update in [dict(meta_overlap="estimate"), dict(summary="demo-data/gwas.tsv"),
                   dict(meta_scheme="samplesize"), dict(tasks=["gwas"])]:
        f.write_text(json.dumps({**spec, **update}))
        assert not plan(tmp_path, "demo-meta")[0]["ready"]
