"""Local short-sequence coordinate lookup in a declared human reference interval."""
import re
from pathlib import Path

REGION = re.compile(r"(chr(?:[1-9]|1[0-9]|2[0-2]|X|Y|M)):([1-9][0-9]{0,8})-([1-9][0-9]{0,8})")
BUILDS = {"GRCh37", "GRCh38"}
SCORES = {"match_score": 2.0, "mismatch_score": -3.0, "open_gap_score": -5.0, "extend_gap_score": -1.0}


def _fasta(path, maximum):
    path = Path(path)
    if not path.is_file():
        raise ValueError("Expected a local FASTA file")
    with path.open("rb") as stream:
        raw = stream.read(4 * maximum + 1025)
    if len(raw) > 4 * maximum + 1024:
        raise ValueError("FASTA file is too large for the bounded local alignment")
    try:
        header, *lines = raw.decode("ascii").splitlines()
    except (ValueError, UnicodeDecodeError) as error:
        raise ValueError("Expected one ASCII FASTA record") from error
    if not header.startswith(">") or not header[1:].strip():
        raise ValueError("Expected one named FASTA record")
    seq = "".join(line.strip() for line in lines).upper()
    if not re.fullmatch(r"[ACGT]+", seq) or len(seq) > maximum:
        raise ValueError(f"Use one unambiguous DNA FASTA record with at most {maximum} bases")
    return header[1:].split()[0], seq


def align_human_window(query_path, reference_path, build, region):
    """Return one unique high-coverage mapping within an operator-declared human window.

    The reference is a plus-strand extract from a trusted human assembly; verify
    its provenance upstream. No whole-genome uniqueness or variant calling.
    No FASTA contents or sample identifiers are returned.
    """
    if build not in BUILDS:
        raise ValueError("Choose human GRCh37 or GRCh38")
    match = REGION.fullmatch(region)
    if not match:
        raise ValueError("Use a human primary chromosome interval such as chr17:1001-1100 (1-based inclusive)")
    chrom, first, last = match[1], int(match[2]), int(match[3])
    size = last - first + 1
    if not 20 <= size <= 20_000:
        raise ValueError("Reference interval must span 20–20,000 bases")
    reference_header, reference = _fasta(reference_path, 20_000)
    _, query = _fasta(query_path, 5_000)
    if reference_header != f"{build}:{region}" or len(reference) != size:
        raise ValueError("Reference FASTA needs exact >BUILD:chr:start-end header and matching base count")
    if len(query) < 20 or len(query) * len(reference) > 15_000_000:
        raise ValueError("Need at least 20 query bases and at most 15 million query-by-reference cells")
    try:
        from Bio import __version__ as biopython_version
        from Bio.Align import PairwiseAligner
    except ImportError as error:
        raise ValueError("Install the HGA alignment extra (Biopython).") from error

    aligner = PairwiseAligner(mode="local", **SCORES)
    scores = {strand: float(aligner.score(reference, query, strand=strand)) for strand in ("+", "-")}
    result = {
        "status": "no_mapping", "build": build, "reference_region": region,
        "coordinate_convention": "1-based inclusive genomic and query coordinates",
        "genome_wide_uniqueness_tested": False, "biopython": biopython_version,
        "query_length": len(query), "scoring": SCORES,
    }
    strand = max(scores, key=scores.get)
    if scores[strand] <= 0:
        return result
    if scores["+"] == scores["-"]:
        return {**result, "status": "ambiguous", "reason": "both strands tie"}
    hits = iter(aligner.align(reference, query, strand=strand))
    alignment = next(hits, None)
    if alignment is None:
        return result
    if next(hits, None) is not None:
        return {**result, "status": "ambiguous", "reason": "multiple optimal alignments in the window"}
    r0, r1 = (int(alignment.coordinates[0, i]) for i in (0, -1))
    q0, q1 = sorted(int(alignment.coordinates[1, i]) for i in (0, -1))
    counts = alignment.counts()
    matched, mismatched, gaps = map(int, (counts.identities, counts.mismatches, counts.gaps))
    identity = matched / (matched + mismatched + gaps)
    coverage = (q1 - q0) / len(query)
    stats = {"score": scores[strand], "identity": identity, "query_coverage": coverage,
             "matches": matched, "mismatches": mismatched, "gap_bases": gaps}
    if coverage < 0.8 or identity < 0.85:
        return {**result, **stats, "reason": "alignment below exploratory identity or coverage threshold"}
    return {**result, **stats, "status": "mapped_in_window", "chromosome": chrom,
            "start": first + r0, "end": first + r1 - 1, "strand": strand,
            "query_start": q0 + 1, "query_end": q1}
