import json

import pytest

from hga import research


def test_lookup_requires_public_consent_and_validates_input(monkeypatch):
    def no_network(*args, **kwargs):
        pytest.fail("Unexpected network call")
    monkeypatch.setattr(research, "_request", no_network)
    with pytest.raises(ValueError, match="allow-public"):
        research.lookup("BRCA1", "gene", False)
    with pytest.raises(ValueError, match="gene symbol"):
        research.lookup("/private/sample.vcf", "gene", True)


def test_lookup_returns_only_exact_human_public_gene(monkeypatch):
    def request(action, **query):
        if action == "esearch":
            return {"esearchresult": {"count": "2", "idlist": ["672", "12189"]}}
        return {"result": {"672": {"name": "BRCA1", "organism": {"taxid": 9606},
                                    "chromosome": "17", "maplocation": "17q21.31"},
                           "12189": {"name": "Brca1", "organism": {"taxid": 10090}}}}
    monkeypatch.setattr(research, "_request", request)
    monkeypatch.setattr(research.time, "sleep", lambda _: None)
    assert [x["id"] for x in research.lookup("BRCA1", "gene", True)["results"]] == ["672"]


def test_gmt_enrichment_keeps_zero_overlap_terms_in_bh(tmp_path):
    genes, background, gmt = [tmp_path / x for x in ("g.txt", "b.txt", "sets.gmt")]
    genes.write_text("A\nB\n")
    background.write_text("A\nB\nC\nD\n")
    gmt.write_text("Set1\t-\tA\tB\nSet2\t-\tC\tD\n")
    data = research.enrich(genes, background, gmt)["tests"]
    assert [item["overlap"] for item in data] == [2, 0]
    assert data[0]["p"] == pytest.approx(1 / 6)
    assert data[0]["q_bh"] == pytest.approx(1 / 3)


def test_annotated_vcf_json_qc_drops_sample_data(tmp_path):
    path = tmp_path / "annotated.json"
    path.write_text(json.dumps({"header": {"genomeAssembly": "GRCh38", "samples": ["private"]},
                                "positions": [{"samples": [{"genotype": "0/1"}],
                                               "variants": [{"dbsnp": ["rs1"], "clinvar": [{}]}]}]}))
    result = research.annotation_qc(path, "GRCh38")
    assert result["with_clinvar_annotation"] == 1
    assert result["with_dbsnp_annotation"] == 1
    assert "private" not in json.dumps(result) and "rs1" not in json.dumps(result)
    with pytest.raises(ValueError, match="genomeAssembly"):
        research.annotation_qc(path, "GRCh37")
