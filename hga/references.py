"""Local-first resource planning for registered HGA workflows and standalone recipes."""
import hashlib
import json
import re
from importlib.resources import files
from pathlib import Path

from .pipeline_config import RESOURCES
from .reference_cache import PublicAsset, ReferenceCache

POLICY = {
    **{key: ("study", desc) for key, desc in RESOURCES.items()},
    "meta_studies": ("study", "At least two independent files of canonical GWAS statistics"),
    "summary": ("study", "GWAS summary with SNP, CHR, POS, EA, NEA, EAF, BETA, SE, P, N"),
    "dosage": ("study", "Effect-allele dosage with sample IDs; registered PLINK can generate this"),
    "rvtests_vcf": ("study", "QCed BGZF .vcf.gz with adjacent Tabix .tbi"),
    "rvtests_sets": ("study", "RVTESTS set names and chrom:start-end intervals"),
    "rvtests_test": ("parameter", "cmc, zeggini, exactCMC, skat or skato"),
    "variant_sets": ("study", "Prespecified SET, SNP, EA, NEA membership table"),
    "burden_pheno": ("study", "One phenotype with IID and Y, matched to genotype samples"),
    "burden_model": ("parameter", "linear for quantitative Y or fisher for unadjusted 0/1 status"),
    "traits": ("study", "Measured expression/phenotype with matching sample IDs"),
    "covariates": ("study", "Numerical covariates indexed by matching IID"),
    "pheno": ("study", "FID/IID and trait value matching the PLINK cohort"),
    "qcovar": ("study", "FID/IID and numeric GREML covariates"),
    "h5ad": ("study", "Local AnnData with raw counts and applicable labels"),
    "spatial_results": ("study", "Existing gsMap spot-level spatial LDSC result table"),
    "spatial_coords": ("study", "Matching spot/x/y table or H5AD spatial coordinates"),
    "gene_list": ("study", "Your query gene symbols"),
    "gene_background": ("study", "Genes actually tested in your analysis"),
    "gmt": ("curated", "Local GMT allowed for your project; no generic substitute"),
    "annotated_json": ("study", "Locally generated, pre-annotated Nirvana JSON"),
    "query_fasta": ("study", "One local short human DNA query FASTA"),
    "reference_fasta": ("curated", "Exact trusted reference window with build and coordinates"),
    "input_vcf": ("study", "Your local human-germline VCF"),
    "clinvar_vcf": ("curated", "Local official ClinVar VCF in exactly the declared build"),
    "ldm": ("curated", "Single GCTB native .info/.bin pair, matched build and ancestry"),
    "rsid": ("parameter", "Public rsID only; not a reference data file"),
}
EXTRAS = {
    "gsmap_run": ("gsMap 1.x", "Official 1.x resource directory: GRCh37 GTF, SNP list, LDSC weights, mode-specific LD or weights/baseline; plus a matching GWAS and spatial input.", "https://yanglab.westlake.edu.cn/gsmap/document/software"),
    "gcta_tutorial": ("GCTA official tests", "Pinned upstream test dataset is listed, but full binary delivery was not verified; do not use this as research LD.", "https://github.com/jianyangqt/gcta/tree/c6bbbee59b5b4960cae1893ad4afd63ab0fba726/test/tests/data"),
    "gctb_production": ("GCTB SBayesR", "Official EUR sparse LD release is large and distributed in a layout that must be curated into a verified single HGA-compatible prefix. For SBayesRC supply the eigen panel and annotations separately.", "https://gctbhub.cloud.edu.au/software/gctb/#Download"),
    "osca_native": ("OSCA", "Command-specific local BOD/ORM, traits and covariates; do not replace a cohort.", "https://yanglab.westlake.edu.cn/software/osca/"),
    "gcta_native": ("GCTA", "Command-specific local PLINK/GRM, phenotypes and/or suitable matching LD. Use the registered task when possible.", "https://yanglab.westlake.edu.cn/software/gcta/"),
    "region_plot": ("HGA regional plotting", "Existing HGA alignment.tsv and smr.smr and/or coloc.tsv; no new LD download.", None),
    "public_lookup": ("NCBI / ClawBio", "Public gene symbol or rsID only. It is an online lookup, not a downloadable local reference.", None),
}
SPECIAL = {
    "cpic_catalogue": (r"\bcpic\b|用药指南|药物基因组", "cpic_catalogue"),
    "gsmap_run": (r"\bgsmap\b|空间.{0,3}ldsc", "gsmap_run"),
    "osca_native": (r"\bosca\b|\boreml\b|\bmoment\b", "osca_native"),
    "gcta_native": (r"\bgcta\b|\bfastgwa\b", "gcta_native"),
    "region_plot": (r"(smr|coloc|共定位).{0,30}(区域图|区域对比图|regional\s*plot)", "region_plot"),
    "public_lookup": (r"\bncbi\b|\bpubmed\b|文献检索", "public_lookup"),
    "bench_geuvadis": (r"\bgeuvadis\b", "bench_geuvadis"),
    "bench_pbmc": (r"\bpbmc3k\b", "bench_pbmc"),
    "gcta_tutorial": (r"(gcta).{0,15}(教程|示例|tutorial|example)|(教程|tutorial).{0,15}gcta", "gcta_tutorial"),
    "gctb_tutorial": (r"(gctb|sbayesr).{0,15}(教程|示例|tutorial|example)|(教程|tutorial).{0,15}gctb", "gctb_tutorial"),
}

# Only these non-remote index fields can supply a local resource path.
LOCAL_ROLES = {"ld_panel", "gctb_ldm", "clinvar_vcf", "gmt", "cpic_catalogue"}
IGNORED_PATTERNS = r"不要|排除|不运行|不下载|不重跑|without|\bexclude\b|don't|\bno download\b"


def registry():
    info = json.loads(files("hga").joinpath("reference_assets.json").read_text(encoding="utf-8"))
    return {row["asset_id"]: row for row in info}


def _public_asset(row):
    keys = ("asset_id", "filename", "url", "sha256", "max_bytes", "size_bytes")
    params = {key: row[key] for key in keys if key in row}
    params["asset_id"] = row.get("directory_id", row["asset_id"])
    return PublicAsset(**params)


def _root_path(root, value):
    candidate = Path(value)
    if candidate.is_absolute():
        raise ValueError("Reference paths must be relative to the registered workspace")
    p = (root / candidate).resolve()
    if not p.is_relative_to(root):
        raise ValueError("Reference resolves outside the registered workspace")
    return p


def _exists(root, value, suffixes=("",)):
    if not value or not isinstance(value, str):
        return False
    try:
        base = _root_path(root, value)
        for suffix in suffixes:
            child = _root_path(root, value + suffix)
            if not child.is_file() or not child.stat().st_size or (suffix and child != Path(str(base) + suffix)):
                return False
        return True
    except (OSError, RuntimeError, ValueError):
        return False


def _local_index(root):
    path = _root_path(root, "reference_library.json")
    if not path.is_file():
        return []
    with path.open("rb") as stream:
        raw = stream.read(256 * 1024 + 1)
    if len(raw) > 256 * 1024:
        raise ValueError("Local resource index is too large")
    rows = json.loads(raw)
    allowed = {"role", "path", "build", "ancestry"}
    if not isinstance(rows, list) or any(
        not isinstance(row, dict) or set(row) - allowed or row.get("role") not in LOCAL_ROLES
        or not isinstance(row.get("path"), str) or row.get("build") not in (None, "GRCh37", "GRCh38")
        or not isinstance(row.get("ancestry", ""), str) for row in rows
    ):
        raise ValueError("Invalid local reference index; see the documented schema")
    return rows


def _index_match(root, role, build=None, ancestry=None, suffixes=("",)):
    matches = []
    for row in _local_index(root):
        if row["role"] != role or (build and build != row.get("build")):
            continue
        if ancestry and ancestry.casefold() != row.get("ancestry", "").casefold():
            continue
        if _exists(root, row["path"], suffixes):
            rel = _root_path(root, row["path"]).relative_to(root).as_posix()
            if role in {"ld_panel", "gctb_ldm"} and rel.startswith(
                (".hga-reference-cache/gcta-tutorial/", ".hga-reference-cache/gctb-tutorial/", "bench-cache/")
            ):
                continue
            matches.append(rel)
    matches = sorted(set(matches))
    if len(matches) > 1:
        return None, "ambiguous_local_reference"
    return (matches[0], "local_index") if matches else (None, "missing")


def _asset_for(rows, role, build=None):
    matches = [row for row in rows.values() if row["role"] == role and (build is None or row.get("build") == build)]
    if role == "clinvar_vcf" and build is None:
        return None
    if len(matches) > 1:
        raise ValueError("Ambiguous built-in reference; choose a version explicitly")
    return matches[0] if matches else None


def _cache_status(root, row):
    if row["role"].startswith("bench_"):
        relative = "bench-cache/" + row["filename"]
        if _exists(root, relative):
            p = _root_path(root, relative)
            with p.open("rb") as h:
                valid = hashlib.file_digest(h, "sha256").hexdigest() == row["sha256"]
            return {"status": "verified" if valid else "invalid", "path": str(p)}
    return ReferenceCache(root).status(_public_asset(row))


def _reference_choice(root, role, build, ancestry, *, asset=None, default=None, suffixes=("",)):
    local, status = _index_match(root, role, build, ancestry, suffixes)
    if local or status == "ambiguous_local_reference":
        return local, status
    if asset:
        found = _cache_status(root, asset)
        if found["status"] == "verified":
            return Path(found["path"]).resolve().relative_to(root).as_posix(), "verified_cache"
        if found["status"] == "invalid":
            return None, "invalid_cache"
    if default and _exists(root, default):
        # Conventional ClinVar location is only a candidate until its build is validated below.
        if role != "clinvar_vcf" or _clinvar_prefix_ok(root / default, build):
            return default, "local_default"
    return None, "download_available" if asset else "missing"


def _clinvar_prefix_ok(path, build):
    import gzip

    from .human_vcf import _build
    try:
        opener = gzip.open if path.name.endswith(".gz") else open
        assembly = set()
        wanted = {"CLNSIG", "CLNREVSTAT", "CLNDN"}
        with opener(path, "rt", encoding="utf-8") as stream:
            for _ in range(2000):
                line = stream.readline(65537)
                if not line or len(line) > 65536:
                    return False
                if line.startswith("#CHROM\t"):
                    return assembly == {build} and not wanted
                if line.startswith(("##reference=", "##assembly=")):
                    token = _build(line.split("=", 1)[1].strip())
                    if token:
                        assembly.add(token)
                if line.startswith("##INFO=<ID="):
                    wanted.discard(line[11:].split(",", 1)[0])
    except (OSError, UnicodeError, EOFError):
        return False
    return False


def resolved_overrides(root, study, steps, rows=None):
    """Pure workspace preflight: bind only unambiguous, compatible local resources."""
    root = root.resolve()
    rows = registry() if rows is None else rows
    chosen = {}
    steps = set(steps)
    if "clinvar_annotate" in steps and not study.clinvar_vcf and study.build:
        asset = _asset_for(rows, "clinvar_vcf", study.build)
        val, _ = _reference_choice(root, "clinvar_vcf", study.build, None, asset=asset,
                                  default=f"references/clinvar/{study.build}/clinvar.vcf.gz")
        if val and _clinvar_prefix_ok(root / val, study.build):
            chosen["clinvar_vcf"] = val
    if "gene_set_enrichment" in steps and not study.gmt:
        val, _ = _index_match(root, "gmt")
        if val:
            chosen["gmt"] = val
    # These can only be local references selected by the operator. Do not substitute public teaching panels.
    if steps & {"smr", "cojo", "sbayesr", "sbayes", "magma", "fusion"} and study.build and study.ancestry and not steps & {"plink", "grm", "greml", "regenie", "saige_gene", "bayes", "fastgwa"}:
        if not study.ldm and ("sbayes" in steps or ("sbayesr" in steps and not study.bfile)):
            ldm, _ = _index_match(root, "gctb_ldm", study.build, study.ancestry, (".info", ".bin"))
            if ldm and ldm.endswith((".full", ".band", ".shrunk", ".sparse")):
                chosen["ldm"] = ldm
        if not study.bfile and (steps & {"smr", "cojo", "magma", "fusion"} or ("sbayesr" in steps and not (study.ldm or chosen.get("ldm")))):
            bed, _ = _index_match(root, "ld_panel", study.build, study.ancestry, (".bed", ".bim", ".fam"))
            if bed:
                chosen["bfile"] = bed
        if (chosen.get("bfile") or chosen.get("ldm")) and not (study.ld_build and study.ld_build != study.build) and not (study.ld_ancestry and study.ld_ancestry != study.ancestry):
            chosen.update(ld_build=study.build, ld_ancestry=study.ancestry)
        elif chosen.get("bfile") or chosen.get("ldm"):
            chosen.pop("bfile", None)
            chosen.pop("ldm", None)
    return chosen


def _parse_question(question, study=None):
    from .agent import match_tasks
    if not question or len(question) > 1500 or re.search(IGNORED_PATTERNS, question, re.I):
        raise ValueError("Use a short positive task description or choose exact --task entries")
    q = question.casefold()
    extras = [v for pattern, v in SPECIAL.values() if re.search(pattern, q)]
    from .agent import native_matches
    from .plan import resolve_tasks
    if study and study.tasks == ["upstream"]:
        if native_matches(study, q):
            return ["upstream"], []
        raise ValueError("Check the registered upstream workflow")
    tasks = match_tasks(q, resolve_tasks(study.tasks) if study else ())
    if "gcta_native" in extras and set(tasks) & {"grm", "greml", "cojo", "fastgwa"}:
        extras.remove("gcta_native")
    if "gsmap_run" in extras and ("spatial_plot" in tasks or re.search(r"只画|重画|出图|plot only|既有|已有|only plot", q)):
        extras.remove("gsmap_run")
        tasks.append("spatial_plot")
    if "region_plot" in extras:
        tasks = [task for task in tasks if task not in ("smr", "coloc", "gwas", "cis_qtl")]
    if "gcta_tutorial" in extras and "gcta_native" in extras:
        extras.remove("gcta_native")
    if "gctb_tutorial" in extras:
        tasks = [task for task in tasks if task != "sbayesr"]
    elif re.search(r"\bgctb\b", q) and not set(tasks) & {"bayes", "sbayes", "sbayesr", "sbayesrc", "prs_score", "prs_sbayesr", "prs_sbayesrc"}:
        tasks.append("upstream")
    if not tasks and not extras:
        raise ValueError("No supported intent recognized; use the registered task name")
    return list(dict.fromkeys(tasks)), list(dict.fromkeys(extras))


def reference_plan(root, *, study_id=None, question=None, tasks=None, build=None, download=False, budget_mib=512):
    """Describe required resources; only explicitly enabled, built-in public assets can download."""
    from .plan import (
        SUFFIXES,
        TASKS,
        TOOLS,
        Study,
        executable,
        get_study,
        resolve_tasks,
        study_steps,
    )

    root = Path(root).resolve()
    if not root.is_dir():
        raise ValueError("Select an existing HGA workspace")
    if not 1 <= budget_mib <= 4096:
        raise ValueError("Choose a download budget from 1 to 4096 MiB")
    if question:
        q = question.casefold()
        named_builds = set()
        for normalized, pattern in (("GRCh37", r"\bgrch37\b|\bhg19\b"), ("GRCh38", r"\bgrch38\b|\bhg38\b")):
            if re.search(pattern, q):
                named_builds.add(normalized)
        if len(named_builds) > 1 or (build and named_builds and build not in named_builds):
            raise ValueError("Multiple incompatible reference builds in the request")
        if named_builds:
            build = next(iter(named_builds))
    if build not in (None, "GRCh37", "GRCh38"):
        raise ValueError("Unsupported reference build")
    if tasks and question:
        raise ValueError("Use --task or --question, not both")
    study = get_study(root, study_id) if study_id else None
    if question:
        selected, extras = _parse_question(question, study)
    elif tasks:
        supported = set(TASKS) | set(EXTRAS) | {item[1] for item in SPECIAL.values()}
        if set(tasks) - supported:
            raise ValueError("Unknown reference planning task")
        selected, extras = [x for x in tasks if x in TASKS], [x for x in tasks if x not in TASKS]
    else:
        selected, extras = [], []
        if not study_id:
            raise ValueError("Provide a study, natural-language question or task")
    if study and build and study.build and study.build != build:
        raise ValueError("Requested build conflicts with the registered study")
    if study and selected and not set(selected) <= set(resolve_tasks(study.tasks)):
        raise ValueError("Requested actions are not registered for this study")
    if not (selected or extras) and study:
        selected = study.tasks
    steps = study_steps(study, selected) if study else resolve_tasks(selected)
    study = study or Study(tasks=selected or ["gwas"], build=build)
    build = study.build or build
    if build and not study.build:
        study = study.model_copy(update={"build": build})
    rows = registry()
    remaining = budget_mib * 1024**2
    requirements, transfers = [], []

    def handle_asset(row):
        nonlocal remaining
        status = _cache_status(root, row)
        asset = _public_asset(row)
        if status["status"] == "verified":
            transfers.append({"asset_id": row["asset_id"], "status": "verified_cache", "downloaded": False})
            return "verified_cache", Path(status["path"]).resolve().relative_to(root).as_posix()
        if status["status"] == "invalid":
            transfers.append({"asset_id": row["asset_id"], "status": "invalid_cache", "downloaded": False})
            return "invalid_cache", None
        if not download:
            return "download_available", None
        bound = row.get("size_bytes") or row["max_bytes"]
        if bound > remaining:
            return "over_budget", None
        remaining -= bound
        try:
            result = ReferenceCache(root).ensure(asset, download=True)
        except (OSError, RuntimeError, ValueError) as exc:
            transfers.append({"asset_id": row["asset_id"], "status": "download_failed", "error": str(exc)})
            return "download_failed", None
        transfers.append({"asset_id": row["asset_id"], "status": "verified_cache", "downloaded": bool(result.get("downloaded"))})
        return "verified_cache", Path(result["path"]).resolve().relative_to(root).as_posix()

    overrides = resolved_overrides(root, study, steps, rows)
    from .pipeline_config import requirements as input_requirements
    required = input_requirements(study, steps, TASKS)
    if "plink" in steps and "dosage" in required and not study.dosage:
        required.pop("dosage")
    if "sbayesr" in steps and "sbayes" not in steps and not (study.ldm or overrides.get("ldm")) and (study.bfile or overrides.get("bfile")):
        uses = required.pop("ldm", [])
        required.setdefault("bfile", []).extend(uses)
    for key, used in required.items():
        value = overrides.get(key, getattr(study, key)) if key in ("ld_build", "ld_ancestry") else getattr(study, key)
        if key == "bfile":
            role = "study" if set(used) & {"plink", "grm", "greml", "regenie", "saige_gene", "bayes", "fastgwa"} else "curated"
            desc = "Matching study cohort or ancestry/build-matched LD: same .bed/.bim/.fam prefix"
        else:
            role, desc = POLICY.get(key, ("parameter", key))
            if key in {"prs_eigen", "prs_ldpanel", "prs_annot", "magma_gene_loc", "fusion_weights",
                       "predixcan_model", "predixcan_covariance", "multixcan_models", "multixcan_covariance"}:
                role = "curated"
        if key == "bfile" and role == "curated":
            desc += "; no tutorial/1000 Genomes default for production COJO"
        if key == "ldm" and "sbayesr" in used:
            desc += "; large public resources: https://gctbhub.cloud.edu.au/software/gctb/#Download"
        asset = _asset_for(rows, "clinvar_vcf", build) if key == "clinvar_vcf" else None
        if key == "meta_studies":
            ok = len(value) >= 2 and all(_exists(root, v) for v in value)
            status = "local_declared" if ok else "invalid_declared_path" if value else "study_input_required"
            path = None
        elif role == "parameter":
            status = "provided" if value else "parameter_required"
            if key in ("ld_build", "ld_ancestry", "twas_build", "prs_target_build"):
                expected = study.ancestry if key == "ld_ancestry" else study.build
                if expected and value and expected != value:
                    status = "incompatible_reference_metadata"
            path = None
        elif value:
            ok = _exists(root, value, SUFFIXES.get(key, ("",)))
            status, path = ("local_declared", value) if ok else ("invalid_declared_path", None)
        elif key in overrides:
            status, path = ("verified_cache" if overrides[key].startswith(".hga-reference-cache/") else "local_reused"), overrides[key]
        elif key == "clinvar_vcf" and build is None:
            status, path = "reference_build_required", None
        elif asset:
            _, local_status = _reference_choice(root, "clinvar_vcf", build, None, asset=asset, default=f"references/clinvar/{build}/clinvar.vcf.gz")
            if local_status == "ambiguous_local_reference":
                status, path = local_status, None
            elif local_status == "local_index":
                status, path = "invalid_local_reference", None
            else:
                status, path = handle_asset(asset)
        else:
            status, path = ("study_input_required" if role == "study" else "compatible_local_reference_required"), None
        requirements.append({"input": key, "used_by": sorted(set(used)), "kind": role,
                             "description": desc, "status": status, "path": path,
                             "official_source": (asset["url"] if asset else
                                 ("https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_" + build + "/"
                                  if key == "clinvar_vcf" and build else None)),
                             "bytes": asset.get("size_bytes") if asset else None})

    for extra in extras:
        if extra in EXTRAS:
            label, details, url = EXTRAS[extra]
            requirements.append({"input": extra, "used_by": [label], "kind": "workflow_specific",
                                 "description": details, "status": "see_workflow", "official_source": url})
            continue
        same = [row for row in rows.values() if row["role"] == extra]
        if not same:
            requirements.append({"input": extra, "kind": "public", "status": "not_in_catalogue"})
        for row in same:
            local, local_status = _index_match(root, extra) if extra == "cpic_catalogue" else (None, "missing")
            if local or local_status == "ambiguous_local_reference":
                status, path = local_status, local
            else:
                status, path = handle_asset(row)
            requirements.append({"input": row["asset_id"], "used_by": [extra], "kind": "example_only" if "bench" in extra or "tutorial" in extra else "public",
                                 "status": status, "path": path, "official_source": row["url"], "bytes": row.get("size_bytes"), "asset_build": row.get("build"),
                                 "asset_ancestry": row.get("ancestry"), "scope": row.get("scope")})

    if steps and set(steps) - {"scdrs", "single_cell", "clawbio", "spatial_plot", "gene_set_enrichment"} and not build:
        requirements.append({"input": "build", "kind": "parameter", "status": "parameter_required", "description": "Declare GRCh37 or GRCh38"})
    if "upstream" in steps:
        for name, item in study.native_inputs.items():
            ok = _exists(root, item.path, item.parts())
            requirements.append({"input": f"native.{name}", "kind": "study", "used_by": ["upstream"],
                                 "status": "local_declared" if ok else "invalid_declared_path"})
    if set(steps) & {"cojo", "smr", "sbayesr"}:
        for key in ("ancestry", "ld_build", "ld_ancestry"):
            if key in required:
                continue
            value = overrides.get(key, getattr(study, key))
            expected = study.build if key == "ld_build" else study.ancestry if key == "ld_ancestry" else None
            label = "incompatible_reference_metadata" if value and expected and value != expected else "provided" if value else "parameter_required"
            requirements.append({"input": key, "kind": "parameter", "status": label,
                                 "description": "Must match the subset and coordinate system in the analysis"})
    if "coloc" in steps and study.outcome_type == "quant":
        requirements.append({"input": "outcome_sd", "kind": "parameter",
                             "status": "provided" if study.outcome_sd else "parameter_required"})
    packages = {"tensorqtl": "tensorqtl", "single_cell": "scanpy", "human_align": "biopython"}
    tools = sorted({TOOLS[step] for step in steps if step in TOOLS})
    from .upstream import prefix
    available = {tool: bool(executable(tool)) for tool in tools}
    additional = {step.tool for step in study.native_steps} if "upstream" in steps else set()
    for step in steps:
        additional.update({"metasoft": ["metasoft"], "fusion": ["fusion"], "spredixcan": ["spredixcan"],
                           "smultixcan": ["spredixcan", "smultixcan"], "prs_cs": ["prscs"]}.get(step, []))
    for tool in sorted(additional):
        try:
            prefix(tool, executable, root)
            available[tool] = True
        except ValueError:
            available[tool] = False
    return {"study": study_id, "resolved_tasks": steps + extras, "build": build,
            "requirements": requirements, "native_tools": available,
            "python_packages": {step: packages[step] for step in steps if step in packages},
            "transfers": transfers, "remaining_budget_bytes": remaining, "research_inputs_sent": False}
