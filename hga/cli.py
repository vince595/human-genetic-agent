import argparse
import json
import os
import sys
from pathlib import Path

from . import __version__
from .agent import act, catalog, propose
from .demo import generate, generate_burden
from .engine import verify
from .plan import TASKS
from .upstream import INDEX, describe


def main():
    parser = argparse.ArgumentParser(prog="hga")
    parser.add_argument("--version", action="version", version=f"HGA {__version__}")
    parser.add_argument("--root", type=Path, default=Path(os.getenv("HGA_WORKSPACE", "workspace")))
    commands = parser.add_subparsers(dest="command", required=True)
    demo = commands.add_parser("demo", help="Generate and run synthetic studies")
    demo.add_argument("--burden", action="store_true", help="Create both burden examples and run linear")
    commands.add_parser("schema", help="Print the JSON Schema for registered study files")
    commands.add_parser("list", help="List studies and actions")
    fetch = commands.add_parser(
        "fetch-tools", help="Install checksum-pinned PLINK binaries in this environment"
    )
    fetch_group = fetch.add_mutually_exclusive_group()
    fetch_group.add_argument("--rvtests", action="store_true", help="Install only RVTESTS 2.1.0")
    fetch_group.add_argument(
        "--full", action="store_true", help="Include Linux x86_64 GCTA, OSCA, GCTB and SMR"
    )
    bench = commands.add_parser("bench", help="Run the public-data development benchmark")
    bench.add_argument("--suite", choices=["geuvadis", "geuvadis-full", "pbmc", "full"], default="geuvadis")
    check = commands.add_parser("verify", help="Compare local files with a completed run manifest")
    check.add_argument("run_id")
    ask = commands.add_parser("ask", help="Propose steps offline using Chinese or English keywords")
    ask.add_argument("study")
    ask.add_argument("question")
    for action in ("plan", "run"):
        cmd = commands.add_parser(action)
        cmd.add_argument("study")
        cmd.add_argument("--tasks", choices=list(TASKS), nargs="+")
        if action == "run":
            cmd.add_argument("--prepare-references", action="store_true")
            cmd.add_argument("--reference-budget-mib", type=int, default=512)
    commands.add_parser("mcp", help="MCP over stdio")
    api = commands.add_parser("api", help="Local HTTP API")
    api.add_argument("--port", type=int, default=8765)
    api.add_argument("--host", choices=["127.0.0.1", "0.0.0.0"], default="127.0.0.1")
    tools = commands.add_parser("tools", help="Find upstream analyses and executable settings")
    tools.add_argument("tool", choices=sorted(INDEX), nargs="?")
    native = commands.add_parser("native", help="Forward official options to a locally installed tool")
    native.add_argument("--job-dir", type=Path)
    native.add_argument("tool", choices=sorted(INDEX))
    native.add_argument("flags", nargs=argparse.REMAINDER)
    spatial = commands.add_parser("gsmap", help="Install and run the official gsMap GWAS–spatial CLI (Linux)")
    spatial_actions = spatial.add_subparsers(dest="spatial_action", required=True)
    spatial_actions.add_parser("install", help="Install gsMap in a workspace-local CPU environment")
    spatial_actions.add_parser("check", help="Print the installed gsMap version")
    spatial_run = spatial_actions.add_parser("run", help="Pass explicit arguments to the upstream CLI")
    spatial_run.add_argument("gsmap_flags", nargs=argparse.REMAINDER)
    region = commands.add_parser("plot-region", help="Replot SMR/coloc results to a separate local directory")
    region.add_argument("--run-dir", type=Path, required=True)
    region.add_argument("--out", type=Path, required=True)
    region.add_argument("--feature")
    space = commands.add_parser("plot-spatial", help="Plot an existing official gsMap 1.x spatial LDSC table")
    space.add_argument("--results", type=Path, required=True)
    space.add_argument("--coords", type=Path, required=True)
    space.add_argument("--out", type=Path, required=True)
    space.add_argument("--score", choices=("p", "beta", "z"), default="p")
    space.add_argument("--orientation", choices=("data", "image", "flip-x", "flip-both"), default="data")
    space.add_argument("--title", default="gsMap spatial enrichment")
    space.add_argument("--allow-unmatched-results", action="store_true")
    research = commands.add_parser("research", help="Local research helpers and explicit public NCBI lookups")
    research_actions = research.add_subparsers(dest="research_action", required=True)
    for action in ("gene", "literature"):
        public = research_actions.add_parser(action)
        public.add_argument("symbol")
        public.add_argument("--allow-public-lookup", action="store_true")
    enrich = research_actions.add_parser("enrich")
    enrich.add_argument("--genes", type=Path, required=True)
    enrich.add_argument("--background", type=Path, required=True)
    enrich.add_argument("--gmt", type=Path, required=True)
    annotation = research_actions.add_parser("annotation-qc")
    annotation.add_argument("--json", type=Path, required=True)
    annotation.add_argument("--build", choices=("GRCh37", "GRCh38"), required=True)
    sequence = research_actions.add_parser("align-human", help="Map a local fragment within one trusted human reference window")
    sequence.add_argument("--query", type=Path, required=True)
    sequence.add_argument("--reference", type=Path, required=True)
    sequence.add_argument("--build", choices=("GRCh37", "GRCh38"), required=True)
    sequence.add_argument("--region", required=True)
    vcf = research_actions.add_parser("annotate-vcf", help="Join exact biallelic SNVs to a local ClinVar VCF")
    vcf.add_argument("--vcf", type=Path, required=True)
    vcf.add_argument("--clinvar-vcf", type=Path, required=True)
    vcf.add_argument("--build", choices=("GRCh37", "GRCh38"), required=True)
    vcf.add_argument("--out", type=Path, required=True)
    pgx = research_actions.add_parser("cpic", help="Find public CPIC guideline links, not drug or dose advice")
    pgx.add_argument("--gene", required=True)
    pgx.add_argument("--drug", required=True)
    catalogue = pgx.add_mutually_exclusive_group(required=True)
    catalogue.add_argument("--pairs", type=Path, help="Local current CPIC gene-drug pairs workbook")
    catalogue.add_argument("--fetch-public", action="store_true", help="Download the public workbook with no patient data or search terms")
    refs = commands.add_parser("refs", help="Inspect and optionally cache approved public references")
    refs.add_argument("--study")
    req = refs.add_mutually_exclusive_group()
    req.add_argument("--question")
    req.add_argument("--task", action="append", dest="reference_tasks")
    refs.add_argument("--build", choices=("GRCh37", "GRCh38"))
    refs.add_argument("--download", action="store_true")
    refs.add_argument("--budget-mib", type=int, default=512)
    args = parser.parse_args()
    root = args.root.resolve()
    try:
        if args.command == "tools":
            print(json.dumps({k: describe(k) for k in INDEX if not args.tool or k == args.tool},
                             ensure_ascii=False, indent=2))
            return 0
        if args.command == "refs":
            from .references import reference_plan

            result = reference_plan(root, study_id=args.study, question=args.question,
                                    tasks=args.reference_tasks, build=args.build,
                                    download=args.download, budget_mib=args.budget_mib)
            print(json.dumps(result, indent=2, ensure_ascii=False))
            bad = {"download_failed", "invalid_cache", "over_budget"}
            return 2 if any(row["status"] in bad for row in result["requirements"]) else 0
        if args.command == "gsmap":
            from .gsmap import dispatch

            return dispatch(root, args.spatial_action, getattr(args, "gsmap_flags", []))
        if args.command == "native":
            from .native import run_native

            return run_native(args.tool, args.flags, args.job_dir, root=root)
        if args.command == "fetch-tools":
            from .fetch import fetch_tools

            if args.rvtests:
                from .fetch import fetch_rvtests

                print(json.dumps(fetch_rvtests(), indent=2))
            else:
                print(json.dumps(fetch_tools(args.full), indent=2))
            return 0
        if args.command == "bench":
            from .bench import benchmark

            summary = benchmark(root, args.suite)
            print(json.dumps(summary, indent=2))
            return 0 if summary["passed"] == summary["total"] else 2
        if args.command == "api":
            import uvicorn

            from .server import build_api

            if args.host == "0.0.0.0" and not os.getenv("HGA_TOKEN"):
                parser.error("Set HGA_TOKEN before binding all interfaces")
            uvicorn.run(build_api(root), host=args.host, port=args.port)
            return 0
        if args.command == "mcp":
            from .server import build_mcp

            build_mcp(root).run(transport="stdio")
            return 0
        if args.command == "plot-region":
            from .regional_plot import draw_regional

            original, destination = args.run_dir.resolve(), args.out.resolve()
            if destination.is_relative_to(original):
                raise ValueError("Use a separate output directory outside the original run.")
            if destination.exists() and any(destination.iterdir()):
                raise ValueError("Choose an empty output directory.")
            metadata = original / "manifest.json"
            synthetic = bool(json.loads(metadata.read_text(encoding="utf-8")).get("synthetic")) if metadata.is_file() else False
            result = draw_regional(original, synthetic, args.feature, destination)
            if result is None:
                raise ValueError("No SMR or coloc result found in this HGA run directory.")
        elif args.command == "plot-spatial":
            from .spatial_plot import plot_spatial

            if args.out.exists() and any(args.out.iterdir()):
                raise ValueError("Choose an empty output directory.")
            result = plot_spatial(args.results, args.coords, args.out, score=args.score,
                                  orientation=args.orientation, title=args.title,
                                  allow_unmatched_results=args.allow_unmatched_results)
        elif args.command == "research":
            from . import research as helper

            if args.research_action in ("gene", "literature"):
                db = "gene" if args.research_action == "gene" else "pubmed"
                result = helper.lookup(args.symbol, db, args.allow_public_lookup)
            elif args.research_action == "enrich":
                result = helper.enrich(args.genes, args.background, args.gmt)
            elif args.research_action == "annotation-qc":
                result = helper.annotation_qc(args.json, args.build)
            elif args.research_action == "align-human":
                from .human_alignment import align_human_window

                result = align_human_window(args.query, args.reference, args.build, args.region)
            elif args.research_action == "annotate-vcf":
                from .human_vcf import annotate_vcf

                result = annotate_vcf(args.vcf, args.clinvar_vcf, args.build, args.out)
            else:
                from .pgx_catalog import guideline_index

                if args.fetch_public:
                    from .references import reference_plan

                    root.mkdir(parents=True, exist_ok=True)
                    lookup = reference_plan(root, tasks=["cpic_catalogue"], download=True)
                    pair = lookup["requirements"][0]
                    if not pair.get("path"):
                        raise ValueError("CPIC catalogue preparation failed; inspect with hga refs --task cpic_catalogue.")
                    result = guideline_index(args.gene, args.drug, pairs=root / pair["path"])
                    result["reference_state"] = pair["status"]
                else:
                    result = guideline_index(args.gene, args.drug, pairs=args.pairs)
        elif args.command == "schema":
            from .plan import Study

            result = Study.model_json_schema()
        elif args.command == "list":
            result = catalog(root)
        elif args.command == "verify":
            result = verify(root, args.run_id)
        elif args.command == "demo":
            if args.burden:
                generate_burden(root)
                result = act(root, "demo-burden", None, True)
            else:
                generate(root)
                result = act(root, "demo", None, True)
        elif args.command == "ask":
            result = propose(root, args.study, args.question)
        else:
            if args.command == "run" and args.prepare_references:
                from .references import reference_plan

                prep = reference_plan(root, study_id=args.study, tasks=args.tasks, download=True,
                                      budget_mib=args.reference_budget_mib)
                bad = {"download_failed", "invalid_cache", "over_budget", "ambiguous_local_reference"}
                if any(row["status"] in bad for row in prep["requirements"]):
                    raise ValueError("Reference preparation did not complete; inspect with hga refs --study.")
            result = act(root, args.study, args.tasks, args.command == "run")
        print(json.dumps(result, indent=2, ensure_ascii=False))
        return 0 if result.get("ready", True) and result.get("verified", True) else 2
    except (ValueError, OSError, RuntimeError, ImportError) as exc:
        print(str(exc), file=sys.stderr)
        return 1
