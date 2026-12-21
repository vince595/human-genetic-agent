import gzip
import hashlib
import json
from pathlib import Path

from hga import references
from hga.plan import Study, TASKS, plan


def test_refs_covers_registered_tasks_and_no_io_for_user_inputs(tmp_path, monkeypatch):
    monkeypatch.setattr(references.ReferenceCache, "ensure", lambda *a, **k: (_ for _ in ()).throw(AssertionError()))
    for task in TASKS:
        out = references.reference_plan(tmp_path, tasks=[task])
        assert task in out["resolved_tasks"] and out["requirements"]
    assert not list(tmp_path.iterdir())


def test_natural_language_only_plot_does_not_need_gsmap_resource(tmp_path):
    out = references.reference_plan(tmp_path, question="用已有的 gsMap 结果出图")
    assert out["resolved_tasks"] == ["spatial_plot"]
    assert {x["input"] for x in out["requirements"]} == {"spatial_results", "spatial_coords"}


def test_matched_local_ld_reference_only(tmp_path):
    base = tmp_path / "ld"
    for suf in (".bed", ".bim", ".fam"):
        Path(str(base) + suf).write_bytes(b"example")
    (tmp_path / "reference_library.json").write_text(json.dumps(
        [{"role":"ld_panel", "path":"ld", "build":"GRCh38", "ancestry":"EAS"}]))
    common = dict(tasks=["cojo"], build="GRCh38")
    model = Study(**common, ancestry="EAS")
    assert references.resolved_overrides(tmp_path, model, ["gwas","cojo"])["bfile"] == "ld"
    assert references.resolved_overrides(tmp_path, Study(**common, ancestry="EUR"), ["gwas","cojo"]) == {}
    assert references.resolved_overrides(tmp_path, model, ["gwas","cojo","grm"]) == {}


def test_download_budget_no_network_then_verified_cache_binds_and_reuses(tmp_path, monkeypatch):
    header = ("##fileformat=VCFv4.2\n##reference=GRCh38\n"
              "##INFO=<ID=CLNSIG,Number=1,Type=String,Description=\"demo\">\n"
              "##INFO=<ID=CLNREVSTAT,Number=1,Type=String,Description=\"demo\">\n"
              "##INFO=<ID=CLNDN,Number=1,Type=String,Description=\"demo\">\n"
              "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    payload = gzip.compress(header.encode())
    row = dict(role="clinvar_vcf", build="GRCh38", asset_id="fake-clinvar", filename="clinvar.vcf.gz",
               url="https://example.org/public", sha256=hashlib.sha256(payload).hexdigest(),
               max_bytes=2**21)
    monkeypatch.setattr(references, "registry", lambda: {"fake-clinvar": row})
    calls = []
    def download(self, asset, temp):
        calls.append(asset.url)
        temp.write(payload)
    monkeypatch.setattr(references.ReferenceCache, "_download", download)
    for mode, budget, expected in ((False, 512, "download_available"), (True, 1, "over_budget"), (True, 2, "verified_cache")):
        report = references.reference_plan(tmp_path, question="临床数据库 ClinVar VCF 注释 GRCh38", download=mode, budget_mib=budget)
        assert next(x["status"] for x in report["requirements"] if x["input"]=="clinvar_vcf") == expected
    assert len(calls) == 1
    references.reference_plan(tmp_path, tasks=["clinvar_annotate"], build="GRCh38", download=True)
    assert len(calls) == 1
    (tmp_path / "studies").mkdir()
    (tmp_path / "query.vcf").write_text(header)
    (tmp_path / "studies" / "test.json").write_text(json.dumps(
        {"build":"GRCh38","tasks":["clinvar_annotate"],"input_vcf":"query.vcf"}))
    result, model, inputs, _ = plan(tmp_path, "test")
    assert result["ready"], result
    assert inputs["clinvar_vcf"].read_bytes() == payload
    assert model.clinvar_vcf.startswith(".hga-reference-cache/")
