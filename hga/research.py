"""Optional, explicitly local or public-only human genetics research helpers."""
import gzip
import json
import re
import time
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import HTTPRedirectHandler, build_opener

from scipy.stats import hypergeom

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
SYMBOL = re.compile(r"[A-Za-z][A-Za-z0-9.-]{0,29}")
MAX_JSON = 32 * 1024 * 1024


class _NoRedirect(HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        raise RuntimeError("Unexpected redirect from the NCBI E-utilities endpoint")


def _request(action, **query):
    url = BASE + action + ".fcgi?" + urlencode({"retmode": "json", "tool": "HGA", **query})
    with build_opener(_NoRedirect).open(url, timeout=15) as response:
        payload = response.read(2 * 1024 * 1024 + 1)
    if len(payload) > 2 * 1024 * 1024:
        raise ValueError("NCBI response exceeded the size bound")
    return json.loads(payload)


def lookup(symbol, database, allow_public_lookup):
    if not allow_public_lookup:
        raise ValueError("Public NCBI lookups require --allow-public-lookup; only enter a public human gene symbol.")
    if not SYMBOL.fullmatch(symbol):
        raise ValueError("Use one public human gene symbol, not sequences, variant records, file paths or free text.")
    if database not in {"gene", "pubmed"}:
        raise ValueError("Expected gene or pubmed")
    term = f'"{symbol}"[Gene Name] AND 9606[Taxonomy ID]' if database == "gene" else f'"{symbol}"[Title/Abstract] AND humans[MeSH Terms]'
    search = _request("esearch", db=database, term=term, retmax=8)
    rows = search["esearchresult"]
    ids = rows.get("idlist", [])
    if len(ids) > 8 or not all(isinstance(uid, str) and uid.isdecimal() for uid in ids):
        raise ValueError("Unexpected NCBI identifier list")
    result = {"source": "NCBI E-utilities", "database": database, "query_symbol": symbol,
              "total_matches": int(rows["count"]), "results": []}
    if not ids:
        return result
    time.sleep(0.4)
    summary = _request("esummary", db=database, id=",".join(ids))["result"]
    for uid in ids:
        entry = summary.get(uid, {})
        if database == "gene" and entry.get("name", "").casefold() == symbol.casefold() and str(entry.get("taxid", entry.get("organism", {}).get("taxid"))) == "9606":
            result["results"].append({"id": uid, "symbol": entry["name"], "description": entry.get("description"),
                                      "chromosome": entry.get("chromosome"), "map_location": entry.get("maplocation"),
                                      "url": "https://www.ncbi.nlm.nih.gov/gene/" + uid})
        elif database == "pubmed" and entry.get("title"):
            result["results"].append({"id": uid, "title": entry["title"], "journal": entry.get("source"),
                                      "date": entry.get("pubdate"), "url": "https://pubmed.ncbi.nlm.nih.gov/" + uid + "/"})
    return result


def _symbols(path):
    symbols = {line.strip() for line in Path(path).read_text(encoding="utf-8").splitlines() if line.strip()}
    if not symbols or any(not SYMBOL.fullmatch(x) for x in symbols):
        raise ValueError("Gene lists need one nonempty human gene symbol per line; use one consistent identifier system.")
    return symbols


def enrich(genes, background, gmt):
    observed, universe = _symbols(genes), _symbols(background)
    if not observed <= universe:
        raise ValueError("All query genes must be present in the explicit background")
    tests, seen = [], set()
    with Path(gmt).open(encoding="utf-8") as stream:
        for index, line in enumerate(stream, start=1):
            if not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            name = fields[0]
            if len(fields) < 3 or not name or name in seen or any(not SYMBOL.fullmatch(x) for x in fields[2:]):
                raise ValueError(f"Invalid GMT row {index}: require unique term and gene symbols")
            seen.add(name)
            members = universe.intersection(fields[2:])
            if not members:
                continue
            hits = sorted(observed & members)
            p = float(hypergeom.sf(len(hits) - 1, len(universe), len(members), len(observed)))
            tests.append({"term": name, "genes_in_background": len(members), "overlap": len(hits),
                          "hits": hits, "p": p})
    if not tests:
        raise ValueError("No gene set overlaps the background")
    tests.sort(key=lambda row: (row["p"], row["term"]))
    running = 1.0
    for rank in range(len(tests), 0, -1):
        row = tests[rank - 1]
        running = min(running, row["p"] * len(tests) / rank)
        row["q_bh"] = running
    return {"background_n": len(universe), "query_n": len(observed), "tests": tests}


def annotation_qc(path, build):
    """Count fields in pre-annotated Nirvana JSON; never emit genotypes, identifiers or diagnoses."""
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as stream:
        raw = stream.read(MAX_JSON + 1)
    if len(raw) > MAX_JSON:
        raise ValueError("Decompressed annotation JSON exceeds 32 MiB; use a locally prepared subset")
    payload = json.loads(raw)
    if not isinstance(payload, dict) or not isinstance(payload.get("header"), dict) or not isinstance(payload.get("positions"), list):
        raise ValueError("Expected Nirvana JSON with header and positions")
    aliases = {"GRCh37": "GRCh37", "hg19": "GRCh37", "GRCh38": "GRCh38", "hg38": "GRCh38"}
    declared = payload["header"].get("genomeAssembly")
    if build not in {"GRCh37", "GRCh38"} or not isinstance(declared, str) or aliases.get(declared) != build:
        raise ValueError("Expected a recognized JSON genomeAssembly matching --build")
    out = {"build": build, "positions": len(payload["positions"]), "alleles": 0, "with_dbsnp_annotation": 0,
           "with_clinvar_annotation": 0, "with_transcript_annotation": 0}
    for record in payload["positions"]:
        if not isinstance(record, dict) or not isinstance(record.get("variants"), list):
            raise ValueError("Invalid positions[].variants array")
        for entry in record["variants"]:
            if not isinstance(entry, dict):
                raise ValueError("Invalid variant annotation")
            out["alleles"] += 1
            for key, count in (("dbsnp", "with_dbsnp_annotation"), ("clinvar", "with_clinvar_annotation"),
                               ("transcripts", "with_transcript_annotation")):
                if entry.get(key):
                    out[count] += 1
    return out
