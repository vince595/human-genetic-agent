import hashlib
import json
import platform
import re
from datetime import UTC, datetime
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path
from uuid import uuid4

from . import __version__
from .analysis import align, cis_qtl, gwas
from .backends import run_backend
from .formats import exchange
from .molecular import compare_tensor, single_cell
from .pipeline_config import HANDLERS, PIPELINES
from .plan import Study, Task, plan
from .plots import draw
from .regional_plot import draw_regional
from .reporting import report


def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def verify(root: Path, run_id: str):
    """Identify drift since a completed run without rerunning tools or exposing file contents."""
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]{0,79}-[a-f0-9]{12}", run_id):
        raise ValueError("Invalid run ID")
    root = root.resolve()
    folder = (root / "runs" / run_id).resolve()
    manifest = (folder / "manifest.json").resolve()
    if not folder.is_relative_to(root) or not manifest.is_relative_to(folder):
        raise ValueError("Run outside workspace")
    audit = json.loads(manifest.read_bytes())
    if audit.get("status") != "completed" or audit["run_id"] != run_id:
        raise ValueError("Expected a completed run with a matching ID")
    try:
        _, study, paths, binaries = plan(root, audit["study"], audit["steps"])
    except (ValueError, OSError):
        # A removed study or revoked action cannot authorize a fresh plan.
        return {"run_id": run_id, "verified": False, "changes": ["configuration"]}
    changes = []
    if study != Study.model_validate(audit["config"]):
        changes.append("configuration")
    for category, current in (("inputs", paths), ("executables", binaries)):
        changes.extend(f"{category}/{name}" for name in sorted(current.keys() - audit[category].keys()))
        for name, fingerprint in audit[category].items():
            if name not in current or digest(current[name]) != fingerprint:
                changes.append(f"{category}/{name}")
    for name, fingerprint in audit["outputs"].items():
        path = (folder / name).resolve()
        if not path.is_relative_to(folder) or not path.is_file() or digest(path) != fingerprint:
            changes.append(f"outputs/{name}")
    return {"run_id": run_id, "verified": not changes, "changes": changes}


def versions():
    packages = {"human-genetic-agent": __version__, "python": platform.python_version()}
    for name in (
        "numpy",
        "scipy",
        "pandas",
        "matplotlib",
        "pydantic",
        "gwaslab-agent",
        "clawbio",
        "tensorqtl",
        "torch",
        "anndata",
        "scanpy",
    ):
        try:
            packages[name] = version(name)
        except PackageNotFoundError:
            pass
    return packages


def review(metrics):
    notes = []
    if (
        "tensorqtl" in metrics
        and metrics["tensorqtl"]["pairs"] != metrics["tensorqtl"]["concordant"]
    ):
        notes.append("Numerical disagreement with tensorQTL. Review tensorqtl.tsv.")
    if "smr" in metrics:
        if metrics["smr"].get("lead_se_max_relative_change", 0) > 1e-4:
            notes.append(
                "The reported lead eQTL SE differs from the query by more than 0.01%. Check SMR version and input test distribution."
            )
        notes.append(
            "SMR association alone cannot establish mediation. Check HEIDI and LD assumptions. BESD import may rescale SE from the original P using a normal quantile."
        )
    if "coloc" in metrics:
        notes.append(
            "coloc.abf assumes at most one causal variant per trait in each tested region."
        )
    lookup = metrics.get("clawbio", {})
    if lookup.get("source_errors") or lookup.get("sources_skipped"):
        notes.append(
            "Partial database coverage. Missing counts are unresolved. Review lookup/raw_results.json."
        )
    if metrics.get("gwas", {}).get("wald_p_diff_gt_10x"):
        notes.append(
            "Some reported P values differ >10-fold from a normal Wald test. Check flags.tsv and model type."
        )
    if "rvtests" in metrics:
        notes.append(
            "RVTESTS uses cohort MAF and interval membership. Check rvtests.tsv, the raw "
            "association file and rv.log for missing sets, warnings and phenotype coding."
        )
    if "burden" in metrics:
        notes.append(
            "Inspect burden.tsv and burden_variants.tsv for skipped sets and EA frequency filters. "
            "BH covers tested sets in this run. Check sample independence and effect directions."
        )
        if metrics["burden"]["model"] == "fisher":
            notes.append("Unadjusted carrier Fisher test. Review ancestry, batch and zero cells.")
    if "cis_qtl" in metrics:
        notes.append(
            "BH covers all tested pairs together. Feature-level permutation inference requires a separate analysis."
        )
    if "align" in metrics and "coloc" not in metrics:
        notes.append(
            "Allele alignment only. Shared causal variants and mediation require separate evidence."
        )
        if not metrics["align"]["aligned_pairs"]:
            notes.append("No interpretable pairs. Check identifiers, alleles and coordinates.")
    if {"cojo", "sbayesr", "sbayes", "sbayesrc", "prs_cs", "magma"} & metrics.keys():
        notes.append(
            "Review LD population and allele frequencies against source metadata before interpretation."
        )
    if {"sbayesr", "sbayes", "bayes", "sbayesrc", "prs_cs"} & metrics.keys():
        notes.append(
            "Check independent chains and convergence before interpreting posterior estimates."
        )
    return notes


def run(root: Path, name: str, requested: list[Task] | None = None):
    root = root.resolve()
    public, study, paths, binaries = plan(root, name, requested)
    if not public["ready"]:
        raise ValueError(" | ".join(public["blockers"]))
    run_id = name + "-" + uuid4().hex[:12]
    runs = (root / "runs").resolve()
    if not runs.is_relative_to(root):
        raise ValueError("Run directory outside workspace")
    runs.mkdir(exist_ok=True)
    stage = runs / ("." + run_id)
    stage.mkdir()
    info = dict(public, run_id=run_id, metrics={}, status="running", notes=[])
    commands = []
    audit = {
        "config": study.model_dump(),
        "versions": versions(),
        "commands": commands,
        "started": datetime.now(UTC).isoformat(),
        "platform": platform.platform(),
    }
    try:
        audit["inputs"] = {k: digest(p) for k, p in paths.items()}
        audit["executables"] = {k: digest(p) for k, p in binaries.items()}
        summary = qtl = None
        analysis_paths = paths.copy()
        for step in public["steps"]:
            if step in HANDLERS:
                result = HANDLERS[step].run(step, analysis_paths, study, binaries, stage, commands)
            elif step in PIPELINES:
                from .annotations import functional_masks, vep
                from .cohort import regenie, saige_gene
                from .population import ldsc, scdrs

                actions = {f.__name__: f for f in (vep, functional_masks, regenie, saige_gene, ldsc, scdrs)}
                result = actions[step](analysis_paths, study, binaries, stage, commands)
                if step == "functional_masks":
                    analysis_paths["variant_sets"] = stage / "variant_sets.tsv"
                    analysis_paths["mask_members"] = stage / "mask_members.tsv"
            elif step == "gwas":
                if study.summary_from:
                    filename = ("meta_random.tsv" if study.summary_from == "meta_random"
                                else f"{study.summary_from}_fixed.tsv")
                    source = stage / filename
                else:
                    source = paths["summary"]
                summary, result = gwas(source, stage)
                if study.summary_from:
                    result["summary_from"] = study.summary_from
            elif step == "rvtests":
                from .rvtests import run_rvtests

                result = run_rvtests(paths, study, binaries["rvtest"], stage, commands)
            elif step == "burden":
                from .burden import burden

                result = burden(analysis_paths, study, stage)
            elif step == "cis_qtl":
                qtl, result = cis_qtl(analysis_paths, study.window_bp, stage)
            elif step == "convert":
                result = exchange(analysis_paths, stage)
            elif step == "tensorqtl":
                result = compare_tensor(analysis_paths, qtl, stage)
            elif step == "single_cell":
                result = single_cell(paths["h5ad"], study, stage)
            elif step == "spatial_plot":
                from .spatial_plot import plot_spatial

                detail = plot_spatial(paths["spatial_results"], paths["spatial_coords"], stage,
                                      score=study.spatial_score, orientation=study.spatial_orientation)
                result = {key: val for key, val in detail.items() if key != "outputs"}
            elif step == "gene_set_enrichment":
                from .research import enrich

                detail = enrich(paths["gene_list"], paths["gene_background"], paths["gmt"])
                (stage / "gene_set_enrichment.json").write_text(json.dumps(detail, indent=2), encoding="utf-8")
                result = {"background_n": detail["background_n"], "query_n": detail["query_n"],
                          "n_tested_sets": len(detail["tests"])}
            elif step == "annotation_qc":
                from .research import annotation_qc

                result = annotation_qc(paths["annotated_json"], study.build)
                (stage / "annotation_qc.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
            elif step == "human_align":
                from .human_alignment import align_human_window

                detail = align_human_window(paths["query_fasta"], paths["reference_fasta"], study.build,
                                            study.reference_region)
                (stage / "human_alignment.json").write_text(json.dumps(detail, indent=2), encoding="utf-8")
                result = {"status": detail["status"], "genome_wide_uniqueness_tested": False}
            elif step == "clinvar_annotate":
                from .human_vcf import annotate_vcf

                detail = annotate_vcf(paths["input_vcf"], paths["clinvar_vcf"], study.build, stage / "clinvar")
                result = {"records": detail["records"], **detail["status_counts"]}
            elif step == "align":
                result = align(summary, qtl, stage)
            else:
                result = run_backend(step, study, paths, binaries, summary, stage, commands)
                if step == "plink" and not study.dosage:
                    analysis_paths["dosage"] = stage / "dosage.tsv"
            info["metrics"][step] = result
        draw(summary, qtl, stage, study.synthetic)
        if "smr" in public["steps"] or "coloc" in public["steps"]:
            regional = draw_regional(stage, study.synthetic, feature=study.regional_feature)
            if regional is not None:
                info["metrics"]["regional_plot"] = regional
        if audit["inputs"] != {k: digest(p) for k, p in paths.items()}:
            raise RuntimeError("Inputs changed during analysis")
        if audit["executables"] != {k: digest(p) for k, p in binaries.items()}:
            raise RuntimeError("Executables changed during analysis")
        info.update(
            status="completed", notes=review(info["metrics"]), report=f"runs/{run_id}/report.md"
        )
        report(info, study, stage, audit)
        audit["outputs"] = {
            p.relative_to(stage).as_posix(): digest(p)
            for p in stage.rglob("*")
            if p.is_file() and not p.is_symlink()
        }
    except Exception as exc:
        info["status"] = "failed"
        info.pop("report", None)
        audit["error"] = str(exc)
        raise RuntimeError(f"Failed run {run_id} — {exc}") from exc
    finally:
        audit["finished"] = datetime.now(UTC).isoformat()
        (stage / "manifest.json").write_text(
            json.dumps({**info, **audit}, indent=2, allow_nan=False), encoding="utf-8"
        )
        stage.rename(runs / run_id)
    return info
