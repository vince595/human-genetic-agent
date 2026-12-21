import argparse
import json
import os
import sys
from pathlib import Path

from .agent import act, catalog, propose
from .demo import generate
from .engine import verify
from .plan import TASKS


def main():
    parser = argparse.ArgumentParser(prog="hga")
    parser.add_argument("--root", type=Path, default=Path(os.getenv("HGA_WORKSPACE", "workspace")))
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("demo", help="Generate a synthetic workspace and run the native demo")
    commands.add_parser("list", help="List studies and actions")
    fetch = commands.add_parser(
        "fetch-tools", help="Install checksum-pinned PLINK binaries in this environment"
    )
    fetch.add_argument(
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
    commands.add_parser("mcp", help="MCP over stdio")
    api = commands.add_parser("api", help="Local HTTP API")
    api.add_argument("--port", type=int, default=8765)
    api.add_argument("--host", choices=["127.0.0.1", "0.0.0.0"], default="127.0.0.1")
    native = commands.add_parser("native", help="Run official GCTA or OSCA options explicitly")
    native.add_argument("--job-dir", type=Path)
    native.add_argument("tool", choices=["gcta", "osca"])
    native.add_argument("flags", nargs=argparse.REMAINDER)
    spatial = commands.add_parser("gsmap", help="Install and run the official gsMap GWAS–spatial CLI (Linux)")
    spatial_actions = spatial.add_subparsers(dest="spatial_action", required=True)
    spatial_actions.add_parser("install", help="Install gsMap in a workspace-local CPU environment")
    spatial_actions.add_parser("check", help="Print the installed gsMap version")
    spatial_run = spatial_actions.add_parser("run", help="Pass explicit arguments to the upstream CLI")
    spatial_run.add_argument("gsmap_flags", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    root = args.root.resolve()
    try:
        if args.command == "gsmap":
            from .gsmap import dispatch

            return dispatch(root, args.spatial_action, getattr(args, "gsmap_flags", []))
        if args.command == "native":
            from .native import run_native

            return run_native(args.tool, args.flags, args.job_dir)
        if args.command == "fetch-tools":
            from .fetch import fetch_tools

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
        if args.command == "list":
            result = catalog(root)
        elif args.command == "verify":
            result = verify(root, args.run_id)
        elif args.command == "demo":
            generate(root)
            result = act(root, "demo", None, True)
        elif args.command == "ask":
            result = propose(root, args.study, args.question)
        else:
            result = act(root, args.study, args.tasks, args.command == "run")
        print(json.dumps(result, indent=2, ensure_ascii=False))
        return 0 if result.get("ready", True) and result.get("verified", True) else 2
    except (ValueError, OSError, RuntimeError, ImportError) as exc:
        print(str(exc), file=sys.stderr)
        return 1
