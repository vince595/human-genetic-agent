import json
from pathlib import Path

import pandas as pd
import pytest

from hga.agent import match_tasks, propose
from hga.demo import generate_burden
from hga.engine import run, verify
from hga.plan import TASKS, plan
from hga.references import reference_plan
from hga.reporting import CN


def register(root, **config):
    (root / "studies").mkdir(exist_ok=True)
    (root / "studies/test.json").write_text(json.dumps(dict(synthetic=True, build="GRCh38", **config)))


def annotated():
    return (
        '##fileformat=VCFv4.2\n'
        '##INFO=<ID=CSQ,Number=.,Type=String,Description="Format: Allele|Gene|Consequence|'
        'ALLELE_NUM|CANONICAL|LoF|LoF_filter">\n'
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
        '1\t100\tv0\tG\tA\t.\tPASS\tCSQ=A|ENSG1|stop_gained|1|YES|HC|,A|ENSG1|stop_gained|1|YES|HC|\n'
        '1\t101\tv1\tG\tA\t.\tPASS\tCSQ=A|ENSG1|missense_variant|1|YES||\n'
        '1\t102\tv2\tG\tA\t.\tPASS\tCSQ=A|ENSG2|stop_gained|1|YES|LC|END_TRUNC\n'
        '1\t103\tv3\tG\tA\t.\tPASS\tCSQ=A|ENSG3|stop_gained|1||HC|\n'
        '1\t104\tv4\tG\tA\t.\tLowQual\tCSQ=A|ENSG4|stop_gained|1|YES|HC|\n'
    )


def masked(root, content, **extra):
    generate_burden(root)
    (root / "a.vcf").write_text(content)
    register(root, tasks=["functional_masks", "burden"], vep_vcf="a.vcf",
             mask_types=["lof_hc", "missense", "lof_or_missense"],
             dosage="demo-burden-data/dosage.tsv", burden_pheno="demo-burden-data/pheno.tsv",
             burden_model="linear", **extra)


def test_annotation_to_burden_and_reports(tmp_path):
    masked(tmp_path, annotated())
    expected = ["functional_masks", "burden"]
    assert plan(tmp_path, "test", ["burden"])[0]["steps"] == expected
    refs = reference_plan(tmp_path, study_id="test", tasks=["burden"])
    assert refs["resolved_tasks"] == expected
    assert "variant_sets" not in {r["input"] for r in refs["requirements"]}
    info = run(tmp_path, "test", ["burden"])
    assert info["metrics"]["functional_masks"]["memberships"] == 4
    assert info["metrics"]["burden"]["tested_sets"] == 3
    folder = (tmp_path / info["report"]).parent
    assert set(pd.read_csv(folder / "variant_sets.tsv", sep="\t").SNP) == {"v0", "v1"}
    for file in ["report.html", "report.zh-CN.md", "report.zh-CN.html", "burden_summary.svg",
                 "burden_summary.pdf", "burden_summary.png"]:
        assert (folder / file).stat().st_size > 0
    assert "Methods" in (folder / "report.md").read_text(encoding="utf8")
    assert "研究方法" in (folder / "report.zh-CN.html").read_text(encoding="utf8")
    assert verify(tmp_path, info["run_id"])["verified"]
    assert set(CN) == set(TASKS)


@pytest.mark.parametrize("before,after", [
    ("CSQ=A|", "CSQ=T|"), ("|LoF|", "|Other|"), ("|1|YES", "|2|YES"), ("\t100\t", "\t200\t"),
    ("\tG\tA\t", "\tA\tG\t"), ("\tG\tA\t", "\tG\tA,C\t"), ("v1", "v0"),
])
def test_reject_bad_annotation(tmp_path, before, after):
    masked(tmp_path, annotated().replace(before, after))
    with pytest.raises(RuntimeError):
        run(tmp_path, "test")


def test_vep_contract(tmp_path, monkeypatch):
    from hga import annotations

    generate_burden(tmp_path)
    register(tmp_path, tasks=["vep", "functional_masks"], use_loftee=True, vep_cache_version=115,
             input_vcf="study.vcf")
    cache = tmp_path / "homo_sapiens/115_GRCh38"
    cache.mkdir(parents=True)
    (cache / "info.txt").write_text("test")
    (tmp_path / "study.vcf").write_text("test")
    monkeypatch.setenv("HGA_VEP_CACHE", str(tmp_path))
    monkeypatch.setattr("hga.plan.executable", lambda _: str(Path(__file__).resolve()))
    for key, file in [("PLUGIN", "LoF.pm"), ("ANCESTOR", "anc.fa"), ("GERP", "gerp.bw"),
                      ("CONSERVATION", "known.sql")]:
        (tmp_path / file).write_text("mock")
        monkeypatch.setenv("HGA_LOFTEE_" + key, str(tmp_path / file))
    assert not plan(tmp_path, "test")[0]["ready"]
    (tmp_path / "anc.fa.fai").write_text("mock")

    def fake(cmd, out, label, commands):
        assert "--offline" in cmd and "--allele_number" in cmd and "--plugin" in cmd
        (out / "annotated.vcf").write_text(annotated())

    monkeypatch.setattr(annotations, "execute", fake)
    info = run(tmp_path, "test", ["functional_masks"])
    assert info["steps"] == ["vep", "functional_masks"]
    assert info["metrics"]["functional_masks"]["sets"] == 1


@pytest.mark.parametrize("text,task", [
    ("ldsc heritability", "ldsc"), ("单细胞 scDRS", "scdrs"), ("regenie GWAS", "regenie"),
    ("saige-gene+ SKAT-O", "saige_gene"), ("RVTESTS SKAT-O", "rvtests"),
    ("已注释 VEP 功能掩码", "functional_masks"),
])
def test_intents(text, task):
    assert match_tasks(text.casefold()) == [task]


def test_model_guards(tmp_path):
    register(tmp_path, tasks=["rvtests"], rvtests_test="skat")
    with pytest.raises(ValueError, match="method"):
        propose(tmp_path, "test", "SKAT-O")
    register(tmp_path, tasks=["ldsc"], ld_build="GRCh37", ld_ancestry="EAS", ancestry="EUR")
    assert any("population" in x for x in plan(tmp_path, "test")[0]["blockers"])
    with pytest.raises(ValueError, match="ldsc_other"):
        propose(tmp_path, "test", "LDSC 遗传相关")
    register(tmp_path, tasks=["regenie"], regenie_masks="masks")
    assert "Missing field regenie_sets" in plan(tmp_path, "test")[0]["blockers"]
