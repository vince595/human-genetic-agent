"""Exact human germline ClinVar VCF evidence, without issuing classifications."""
import csv
import gzip
import hashlib
import json
import re
from collections import Counter
from pathlib import Path

CHROM = re.compile(r"(?:chr)?([1-9]|1[0-9]|2[0-2]|X|Y)")
BUILD = re.compile(r"(GRCh37|GRCh38)(?:\.p[0-9]+)?")
ALIASES = {"hg19": "GRCh37", "hg38": "GRCh38", "GCF_000001405.25": "GRCh37", "GCF_000001405.26": "GRCh38", "GCF_000001405.40": "GRCh38"}
INFO = ("CLNSIG", "CLNREVSTAT", "CLNDN")
SITES = ("CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO")
MAX_LINE = 8 * 1024 * 1024
MAX_QUERY_ROWS = 100_000


def _build(value):
    match = BUILD.fullmatch(value)
    return match[1] if match else ALIASES.get(value)


def _fingerprint(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _records(path, build, *, reference=False):
    """Yield bounded VCF records; strip all sample content before returning."""
    if path.name.lower().endswith(".vcf.gz"):
        opener = gzip.open
    elif path.name.lower().endswith(".vcf"):
        opener = open
    else:
        raise ValueError("Use .vcf or .vcf.gz (including bgzip); BCF is not supported.")
    references, fields = set(), set()
    vcf = header = False
    with opener(path, "rt", encoding="utf-8") as stream:
        i = 0
        while line := stream.readline(MAX_LINE + 1):
            i += 1
            if len(line) > MAX_LINE:
                raise ValueError(f"VCF line {i} exceeds 8 MiB.")
            if not header and line.startswith("##"):
                if re.fullmatch(r"##fileformat=VCFv4\.[0-5]", line.strip()):
                    vcf = True
                for prefix in ("##reference=", "##assembly="):
                    if line.startswith(prefix):
                        val = _build(line[len(prefix):].strip())
                        if val:
                            references.add(val)
                m = re.match(r"##INFO=<ID=([^,>]+)", line)
                if m:
                    fields.add(m[1])
                continue
            if not header:
                header_cols = line.rstrip("\r\n").split("\t")
                if not vcf or tuple(header_cols[:8]) != ("#CHROM", *SITES[1:]):
                    raise ValueError("Invalid VCFv4 header or missing fixed columns.")
                if references != {build}:
                    raise ValueError("Both VCFs need matching explicit GRCh37/GRCh38 assembly metadata in ##reference or ##assembly.")
                if reference and not set(INFO) <= fields:
                    raise ValueError("ClinVar VCF must declare CLNSIG, CLNREVSTAT and CLNDN.")
                header = True
                continue
            cols = line.rstrip("\r\n").split("\t", 8)
            if len(cols) < 8 or not re.fullmatch(r"[1-9][0-9]*", cols[1]) or cols[0].startswith("#"):
                raise ValueError(f"Malformed VCF record at line {i}.")
            yield cols[:8]
        if not header:
            raise ValueError("VCF header missing.")


def _key(row):
    chrom = CHROM.fullmatch(row[0])
    if not chrom:
        return None, "unsupported_contig"
    ref, alt = row[3].upper(), row[4].upper()
    if "," in alt:
        return None, "unsupported_multiallelic"
    if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT" or ref == alt:
        return None, "unsupported_not_snv"
    return (chrom[1], int(row[1]), ref, alt), None


def annotate_vcf(vcf, clinvar, build, output):
    """Join primary nuclear human biallelic SNVs without liftover or strand flips."""
    if build not in {"GRCh37", "GRCh38"}:
        raise ValueError("Choose GRCh37 or GRCh38.")
    vcf, clinvar, output = map(Path, (vcf, clinvar, output))
    if vcf.resolve() == clinvar.resolve():
        raise ValueError("Supply separate query and reference VCFs.")
    if output.exists():
        raise ValueError("Choose a new output directory.")
    counts, rows, keys = Counter(), [], set()
    for row in _records(vcf, build):
        if len(rows) >= MAX_QUERY_ROWS:
            raise ValueError("Query exceeds 100,000 records; use a local subset.")
        key, skip = _key(row)
        rows.append((key, skip, row[6]))
        if key:
            keys.add(key)
    evidence = {}
    for refline in _records(clinvar, build, reference=True):
        key, _ = _key(refline)
        if key not in keys:
            continue
        ident = refline[2]
        if not re.fullmatch(r"[1-9][0-9]*", ident):
            raise ValueError("Matching ClinVar record lacks a numeric Variation ID.")
        item = {tag: "" for tag in INFO}
        for field in refline[7].split(";"):
            tag, sep, value = field.partition("=")
            if sep and tag in item:
                item[tag] = "" if value == "." else value
        payload = (ident, *(item[x] for x in INFO))
        if key in evidence and evidence[key] != payload:
            raise ValueError("Ambiguous exact ClinVar match; do not combine conflicting records.")
        evidence[key] = payload
    report = {"build": build, "records": len(rows), "source": "NCBI ClinVar VCF",
              "clinvar_sha256": _fingerprint(clinvar), "query_sha256": _fingerprint(vcf),
              "scope": "Exact equality only; missing evidence does not imply benignity. Research only."}
    output.mkdir(parents=True, exist_ok=False, mode=0o700)
    with (output / "clinvar_evidence.tsv").open("x", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t")
        writer.writerow(("record_number", "chrom", "pos", "ref", "alt", "input_filter", "status",
                         "clinvar_variation_id", *INFO))
        for i, (key, skip, filt) in enumerate(rows, 1):
            item = evidence.get(key)
            status = skip or ("not_in_resource" if item is None else
                              "matched_exact_germline" if item[1] else "exact_match_no_germline_classification")
            counts[status] += 1
            # Do not output free-text FILTER values. PASS and not-evaluated "." are distinct.
            label = filt if filt in {"PASS", "."} else "filtered"
            writer.writerow((i, *(key or ("",) * 4), label, status, *(item or ("",) * 4)))
    report["status_counts"] = dict(sorted(counts.items()))
    (output / "manifest.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return report
