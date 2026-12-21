from pathlib import Path

import pytest

from hga.human_alignment import align_human_window

pytest.importorskip("Bio")

QUERY = "TATGGCGAAGCTGACCGTTACGCTTAC"


def _pair(tmp_path: Path, target: str, query=QUERY):
    region = f"chr17:1001-{1000 + len(target)}"
    ref, fragment = tmp_path / "ref.fa", tmp_path / "query.fa"
    ref.write_text(f">GRCh38:{region}\n{target}\n", encoding="ascii")
    fragment.write_text(f">synthetic_test\n{query}\n", encoding="ascii")
    return fragment, ref, "GRCh38", region


@pytest.mark.parametrize("negative", [False, True])
def test_known_coordinate_and_orientation(tmp_path, negative):
    source = QUERY.translate(str.maketrans("ACGT", "TGCA"))[::-1] if negative else QUERY
    args = _pair(tmp_path, "CGTTTT" + source + "TATTTAGGT")
    r = align_human_window(*args)
    assert r["status"] == "mapped_in_window"
    assert (r["start"], r["end"]) == (1007, 1006 + len(QUERY))
    assert r["strand"] == ("-" if negative else "+")
    assert (r["query_start"], r["query_end"]) == (1, len(QUERY))
    assert r["identity"] == r["query_coverage"] == 1.0
    assert r["genome_wide_uniqueness_tested"] is False
    assert QUERY not in str(r) and "synthetic_test" not in str(r)


def test_equal_optimal_matches_are_not_reported_as_unique(tmp_path):
    args = _pair(tmp_path, QUERY + "GAT" + QUERY)
    result = align_human_window(*args)
    assert result["status"] == "ambiguous" and "start" not in result


def test_reject_reference_header_mismatch(tmp_path):
    fragment, ref, build, region = _pair(tmp_path, QUERY)
    ref.write_text(f">GRCh37:{region}\n{QUERY}\n", encoding="ascii")
    with pytest.raises(ValueError, match="header"):
        align_human_window(fragment, ref, build, region)


def test_reject_low_coverage_false_mapping(tmp_path):
    args = _pair(tmp_path, "CGGCATTAGGCGTGCACAAATGTTTATATTGCAAGAGCAC",
                 query="CGGCATTAGGCGTGCCCGGCTTACACAGGCTCGTGGCTTCCGG")
    result = align_human_window(*args)
    assert result["status"] == "no_mapping" and "start" not in result
