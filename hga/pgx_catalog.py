"""Read public CPIC gene–drug catalogue metadata, never infer a prescription."""
import hashlib
import re
from io import BytesIO
from pathlib import Path
from urllib.parse import urlparse
from urllib.request import HTTPRedirectHandler, build_opener
from zipfile import BadZipFile, ZipFile

CATALOG = "https://files.cpicpgx.org/data/report/current/pair/cpic_gene-drug_pairs.xlsx"
INDEX = "https://www.clinpgx.org/cpic/pairs"
SHEET = "CPIC Gene-Drug Pairs"
MAX_INPUT = 8 * 1024 * 1024
SOURCE_HOSTS = {"cpicpgx.org", "www.cpicpgx.org", "clinpgx.org", "www.clinpgx.org"}


class _NoRedirect(HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        raise RuntimeError("Unexpected redirect from the CPIC public catalogue download")


def _download():
    # The request is for the whole public file. It contains no lookup key or local data.
    with build_opener(_NoRedirect).open(CATALOG, timeout=20) as response:
        return response.read(MAX_INPUT + 1)


def _validate_workbook(raw):
    if len(raw) > MAX_INPUT:
        raise ValueError("CPIC workbook is larger than 8 MiB")
    try:
        with ZipFile(BytesIO(raw)) as z:
            members = z.infolist()
            if len(members) > 200 or sum(m.file_size for m in members) > 32 * 1024 * 1024:
                raise ValueError("CPIC workbook exceeds the archive size bound")
            if any(m.flag_bits & 1 or "vbaproject" in m.filename.lower() for m in members):
                raise ValueError("Encrypted or macro-enabled workbooks are unsupported")
    except BadZipFile as e:
        raise ValueError("Expected the official CPIC .xlsx workbook") from e


def _link(value):
    if not isinstance(value, str) or not value:
        return None
    p = urlparse(value)
    if p.scheme != "https" or p.netloc not in SOURCE_HOSTS or not p.path.startswith("/"):
        return None
    return value


def guideline_index(gene, drug, pairs=None, fetch_public=False):
    if not re.fullmatch(r"[A-Za-z][A-Za-z0-9-]{0,23}", gene):
        raise ValueError("Provide a public human gene symbol; genotypes and sample identifiers are unsupported")
    if not re.fullmatch(r"[A-Za-z][A-Za-z0-9 -]{0,79}", drug):
        raise ValueError("Provide one public generic drug name (letters, digits, spaces, hyphen)")
    if (pairs is None) == (not fetch_public):
        raise ValueError("Choose exactly one of --pairs or --fetch-public")
    if pairs is None:
        raw = _download()
    else:
        path = Path(pairs)
        if path.suffix.lower() != ".xlsx":
            raise ValueError("Expected the current official CPIC .xlsx gene-drug workbook")
        with path.open("rb") as f:
            raw = f.read(MAX_INPUT + 1)
    _validate_workbook(raw)
    from openpyxl import load_workbook

    workbook = load_workbook(BytesIO(raw), read_only=True, data_only=True, keep_links=False)
    try:
        if SHEET not in workbook:
            raise ValueError("Missing official CPIC Gene-Drug Pairs worksheet")
        table = workbook[SHEET].values
        header = next(table, ())
        fields = ("Gene", "Drug", "Guideline", "CPIC Level", "CPIC Level Status", "CPIC Publications (PMID)")
        if not all(header.count(k) == 1 for k in fields):
            raise ValueError("Use the current CPIC workbook schema (not the archive of removed pairs)")
        indices = {k: header.index(k) for k in fields}
        results = []
        for row in table:
            cells = {k: row[i] if i < len(row) else None for k, i in indices.items()}
            if (str(cells["Gene"]).casefold(), str(cells["Drug"]).casefold()) != (gene.casefold(), drug.casefold()):
                continue
            level = str(cells["CPIC Level"]).strip()
            status = cells["CPIC Level Status"]
            pmids = str(cells["CPIC Publications (PMID)"] or "").split(";")
            results.append({"guideline": _link(cells["Guideline"]),
                            "catalogue_level": level if re.fullmatch(r"[A-D](?:/[A-D])?", level) else None,
                            "level_status": status if status in ("Final", "Provisional") else None,
                            "publication_pmids": [id_.strip() for id_ in pmids if id_.strip().isdecimal()]})
        return {"gene": gene.upper(), "drug": drug.lower(), "source_index": INDEX,
                "public_download": CATALOG if pairs is None else None,
                "workbook_sha256": hashlib.sha256(raw).hexdigest(),
                "catalogue_match": bool(results), "records": results,
                "interpretation": "Public guideline index only. No dose, phenotype, or treatment decision. Absence is not evidence that a drug is safe."}
    finally:
        workbook.close()
