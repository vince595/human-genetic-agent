"""Convert declared VEP transcript consequences to allele-specific masks."""
import csv
import gzip
import re
from collections import defaultdict
from pathlib import Path

from .backends import execute


def _header(stream):
    fields = None
    for line in stream:
        if line.startswith("##INFO=<ID=CSQ,"):
            match = re.search(r'Format:\s*([^"]+)', line)
            if match:
                fields = match[1].strip().split("|")
        if line.startswith("#CHROM\t"):
            if fields and len(set(fields)) == len(fields):
                return fields
            break
    raise ValueError("Missing or invalid VEP CSQ Format header")


def vep(paths, study, binaries, out, commands):
    cache = paths["vep_cache_info"].parents[2]
    args = [binaries["vep"], "--offline", "--cache", "--dir_cache", str(cache),
            "--cache_version", str(study.vep_cache_version), "--species", "homo_sapiens",
            "--assembly", study.build, "--format", "vcf", "--vcf", "--allele_number",
            "--canonical", "--no_stats", "--fork", str(study.threads),
            "--input_file", str(paths["input_vcf"]), "--output_file", "annotated.vcf"]
    if study.use_loftee:
        folder = Path(binaries["LoF.pm"]).parent
        if "," in str(folder):
            raise ValueError("Invalid LOFTEE plugin path")
        args += ["--dir_plugins", str(folder), "--plugin",
                 f"LoF,loftee_path:{folder},human_ancestor_fa:{paths['loftee_ancestor']},"
                 f"gerp_bigwig:{paths['loftee_gerp']},conservation_file:{paths['loftee_conservation']}"]
    execute(args, out, "vep_process", commands)
    with (out / "annotated.vcf").open(encoding="utf8") as stream:
        fields = _header(stream)
        if study.use_loftee and not {"LoF", "LoF_filter"} <= set(fields):
            raise ValueError("LOFTEE requested but its annotations are absent")
        records = sum(1 for line in stream if "\tCSQ=" in line or ";CSQ=" in line)
    if not records:
        raise ValueError("No VEP annotations")
    return {"annotated_records": records, "cache_release": study.vep_cache_version,
            "loftee": study.use_loftee}


def functional_masks(paths, study, binaries, out, commands):
    source = paths.get("vep_vcf", out / "annotated.vcf")
    opener = gzip.open if source.suffix == ".gz" else open
    needs_hc = bool(set(study.mask_types) & {"lof_hc", "lof_or_missense"})
    members = defaultdict(list)
    seen = set()
    with opener(source, "rt", encoding="utf8") as stream:
        fields = _header(stream)
        required = {"Gene", "Consequence", "ALLELE_NUM", "Allele"}
        if study.canonical_only:
            required.add("CANONICAL")
        if needs_hc:
            required.update(["LoF", "LoF_filter"])
        if not required <= set(fields):
            raise ValueError(f"Missing CSQ fields {sorted(required - set(fields))}")
        for line in stream:
            chrom, pos, snp, ref, alt, _, flag, info, *_ = line.rstrip("\r\n").split("\t", 8)
            if flag not in ("PASS", "."):
                continue
            chrom = chrom.removeprefix("chr")
            if (not re.fullmatch(r"[1-9]|1[0-9]|2[0-2]", chrom) or not pos.isdigit() or int(pos) < 1
                    or not re.fullmatch(r"[ACGT]+", alt) or not re.fullmatch(r"[ACGT]+", ref)
                    or ref == alt or snp == "." or not re.fullmatch(r"[A-Za-z0-9_:.+-]+", snp)
                    or snp in seen):
                raise ValueError("Use normalized autosomal biallelic records with unique IDs")
            seen.add(snp)
            csq = [v[4:] for v in info.split(";") if v.startswith("CSQ=")]
            if len(csq) != 1:
                raise ValueError("Expected one CSQ entry per passing record")
            selected = set()
            for item in csq[0].split(","):
                annotation = dict(zip(fields, item.split("|"), strict=True))
                if annotation["ALLELE_NUM"] != "1":
                    raise ValueError("Unexpected CSQ allele number")
                if len(ref) == len(alt) == 1 and annotation["Allele"] != alt:
                    raise ValueError("CSQ SNV allele differs from ALT")
                gene = annotation["Gene"]
                if not gene or (study.canonical_only and annotation["CANONICAL"] != "YES"):
                    continue
                if not re.fullmatch(r"[A-Za-z0-9_.-]+", gene):
                    raise ValueError("Invalid CSQ gene identifier")
                consequences = set(annotation["Consequence"].split("&"))
                hc = annotation.get("LoF") == "HC" and not annotation.get("LoF_filter")
                missense = "missense_variant" in consequences
                matches = {"lof_hc": hc, "missense": missense, "lof_or_missense": hc or missense,
                           "synonymous": "synonymous_variant" in consequences}
                for mask in study.mask_types:
                    if matches[mask]:
                        selected.add(f"{gene}_{mask}")
            for name in sorted(selected):
                members[name].append((snp, alt, ref, int(chrom), int(pos)))
    if not members:
        raise ValueError("No variant qualifies for the specified transcript and mask rules")
    with (out / "variant_sets.tsv").open("w", encoding="utf8", newline="") as target, \
            (out / "mask_members.tsv").open("w", encoding="utf8", newline="") as detail:
        small, full = [csv.writer(f, delimiter="\t", lineterminator="\n") for f in (target, detail)]
        small.writerow(["SET", "SNP", "EA", "NEA"])
        full.writerow(["SET", "SNP", "EA", "NEA", "CHR", "POS"])
        for name, variants in sorted(members.items()):
            for row in variants:
                small.writerow([name, *row[:3]])
                full.writerow([name, *row])
    return {"passing_variants": len(seen), "sets": len(members),
            "memberships": sum(map(len, members.values())), "canonical_only": study.canonical_only}
