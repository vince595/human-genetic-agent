from io import BytesIO

import pytest

from hga import pgx_catalog


def workbook():
    pytest.importorskip("openpyxl")
    from openpyxl import Workbook

    w = Workbook()
    w.active.title = pgx_catalog.SHEET
    w.active.append(["Gene", "Drug", "Guideline", "CPIC Level", "CPIC Level Status",
                     "CPIC Publications (PMID)", "Sample", "Dose"])
    w.active.append(["CYP2D6", "codeine", "https://www.clinpgx.org/test", "A", "Final",
                     "111;222", "private-sample", "unwanted personal advice"])
    data = BytesIO()
    w.save(data)
    return data.getvalue()


def test_only_allowlisted_bibliographic_fields_and_exact_pair(tmp_path):
    path = tmp_path / "pairs.xlsx"
    path.write_bytes(workbook())
    got = pgx_catalog.guideline_index("cyp2d6", "Codeine", pairs=path)
    assert got["catalogue_match"]
    assert got["records"][0]["publication_pmids"] == ["111", "222"]
    assert "private-sample" not in str(got) and "unwanted personal advice" not in str(got)
    assert not pgx_catalog.guideline_index("CYP2D6", "other", pairs=path)["catalogue_match"]


def test_public_download_requires_opt_in(monkeypatch):
    monkeypatch.setattr(pgx_catalog, "_download", lambda: pytest.fail("Unexpected external request"))
    with pytest.raises(ValueError, match="exactly one"):
        pgx_catalog.guideline_index("CYP2D6", "codeine")
    with pytest.raises(ValueError, match="public human gene"):
        pgx_catalog.guideline_index("CYP2D6*2/*4", "codeine", fetch_public=True)


def test_public_catalogue_is_downloaded_without_lookup_fields(monkeypatch):
    # No query, sample or path can be passed to the download function.
    monkeypatch.setattr(pgx_catalog, "_download", workbook)
    assert pgx_catalog.guideline_index("CYP2D6", "codeine", fetch_public=True)["catalogue_match"]
