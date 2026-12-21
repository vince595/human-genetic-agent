import csv
import gzip
import json

import pytest

from hga.human_vcf import annotate_vcf

HEADER = "##fileformat=VCFv4.2\n##reference=GRCh38\n"
TAGS = "".join(
    f'##INFO=<ID={tag},Number=1,Type=String,Description="Synthetic field">\n'
    for tag in ("CLNSIG", "CLNREVSTAT", "CLNDN")
)
FIXED = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"


def _inputs(tmp_path):
    query, ref = tmp_path / "query.vcf", tmp_path / "clinvar_fixture.vcf.gz"
    query.write_text(
        HEADER + FIXED + "\tFORMAT\tPRIVATE_SAMPLE_ID\n"
        "chr1\t42\tPRIVATE_ID\tA\tG\t17\tPASS\tPRIVATE_INFO=1\tGT\t0/1\n"
        "chr1\t42\t.\tA\tC\t17\t.\t.\tGT\t0/1\n"
        "chr1\t42\t.\tT\tC\t17\tf\t.\tGT\t0/1\n"
        "chr1\t42\t.\tA\tG,C\t17\tPASS\t.\tGT\t0/1\n"
        "chr1\t43\t.\tAC\tA\t17\tPASS\t.\tGT\t0/1\n"
        "chrM\t43\t.\tA\tC\t17\tPASS\t.\tGT\t0/1\n"
        "chr1\t44\t.\tG\tT\t17\tPASS\t.\tGT\t0/1\n",
        encoding="utf-8",
    )
    with gzip.open(ref, "wt", encoding="utf-8") as stream:
        stream.write(
            HEADER + TAGS + FIXED + "\n"
            "1\t42\t1234\tA\tG\t.\t.\tCLNSIG=Uncertain_significance;CLNREVSTAT=criteria_provided,single_submitter;CLNDN=Synthetic_condition\n"
            "1\t44\t1235\tG\tT\t.\t.\tONC=Benign\n"
        )
    return query, ref


def test_exact_clinvar_site_annotation_without_samples(tmp_path):
    query, ref = _inputs(tmp_path)
    output = tmp_path / "out"
    report = annotate_vcf(query, ref, "GRCh38", output)
    assert report["records"] == 7
    assert report["status_counts"] == {"exact_match_no_germline_classification": 1,
        "matched_exact_germline": 1, "not_in_resource": 2, "unsupported_contig": 1,
        "unsupported_multiallelic": 1, "unsupported_not_snv": 1}
    content = (output / "clinvar_evidence.tsv").read_text(encoding="utf-8")
    assert "PRIVATE" not in content and "0/1" not in content
    rows = list(csv.DictReader(content.splitlines(), delimiter="\t"))
    assert rows[0]["CLNSIG"] == "Uncertain_significance"
    assert rows[0]["clinvar_variation_id"] == "1234"
    assert rows[1]["CLNSIG"] == "" and rows[-1]["clinvar_variation_id"] == "1235"
    assert json.loads((output / "manifest.json").read_text(encoding="utf-8")) == report


def test_reference_mismatch_is_rejected_without_output(tmp_path):
    query, ref = _inputs(tmp_path)
    output = tmp_path / "out"
    with pytest.raises(ValueError, match="assembly metadata"):
        annotate_vcf(query, ref, "GRCh37", output)
    assert not output.exists()


def test_conflicting_exact_matches_are_not_collapsed(tmp_path):
    query, ref = _inputs(tmp_path)
    with gzip.open(ref, "at", encoding="utf-8") as stream:
        stream.write("1\t42\t1234\tA\tG\t.\t.\tCLNSIG=Benign\n")
    with pytest.raises(ValueError, match="Ambiguous exact ClinVar match"):
        annotate_vcf(query, ref, "GRCh38", tmp_path / "out")
