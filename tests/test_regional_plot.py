from pathlib import Path

import pandas as pd
import pytest

from hga.regional_plot import draw_regional


def _inputs(folder: Path):
    records = [
        ["001", "rs1", "1", 8001, 0.001, 0.008, "same"],
        ["001", "rs2", "1", 8201, 0.005, 0.001, "swap"],
        ["001", "rs3", "1", 8301, 0.0001, 0.001, "palindromic"],
        ["002", "rs1", "1", 8001, 0.03, 0.008, "same"],
        ["002", "rs2", "1", 8201, 0.27, 0.001, "same"],
    ]
    pd.DataFrame(
        records, columns=["FEATURE", "SNP", "CHR_QTL", "POS_QTL", "P_QTL", "P_GWAS", "STATUS"],
    ).to_csv(folder / "alignment.tsv", sep="\t", index=False)
    (folder / "smr.smr").write_text(
        "probeID\ttopSNP\tp_SMR\tp_HEIDI\n001\trs1\t0.008\t-9\n002\trs2\t0.002\t0.2\n",
        encoding="utf-8",
    )
    (folder / "coloc.tsv").write_text(
        "FEATURE\tnsnps\tPP.H0.abf\tPP.H1.abf\tPP.H2.abf\tPP.H3.abf\tPP.H4.abf\n"
        "001\t2\t0.03\t0.02\t0.02\t0.03\t0.9\n002\t2\t0.15\t0.2\t0.2\t0.4\t0.05\n",
        encoding="utf-8",
    )


def test_regional_exports_harmonized_region(tmp_path):
    _inputs(tmp_path)
    info = draw_regional(tmp_path, synthetic=True)
    assert info["feature"] == "001"
    assert info["aligned_snps"] == 2
    assert info["coloc"] and info["smr"]
    assert (tmp_path / "regional.png").read_bytes().startswith(b"\x89PNG")
    assert (tmp_path / "regional.pdf").read_bytes().startswith(b"%PDF")
    svg = (tmp_path / "regional.svg").read_text(encoding="utf-8")
    assert "<svg" in svg and "HEIDI P: not available" in svg


def test_regional_smr_only_and_explicit_selection(tmp_path):
    _inputs(tmp_path)
    (tmp_path / "coloc.tsv").unlink()
    info = draw_regional(tmp_path)
    assert info["feature"] == "002" and not info["coloc"]
    info = draw_regional(tmp_path, feature="001")
    assert info["feature"] == "001"


def test_regional_mismatch_rejected(tmp_path):
    _inputs(tmp_path)
    (tmp_path / "alignment.tsv").write_text(
        (tmp_path / "alignment.tsv").read_text().replace("rs2\t1\t8201\t0.005\t0.001\tswap",
                                                         "rs2\t1\t8201\t0.005\t0.001\tpalindromic"),
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="SNP count"):
        draw_regional(tmp_path)


def test_no_results_is_noop(tmp_path):
    assert draw_regional(tmp_path) is None
    assert not (tmp_path / "regional.svg").exists()
