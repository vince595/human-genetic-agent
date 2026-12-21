"""Local transports. Never accept free-form paths, executables, or shell arguments."""

import hmac
import os
from pathlib import Path
from typing import Any

from pydantic import BaseModel, ConfigDict

from . import __version__
from .agent import act, catalog
from .plan import Task


class Request(BaseModel):
    model_config = ConfigDict(extra="forbid")
    study: str
    tasks: list[Task] | None = None


def safe_call(root, request, execute):
    try:
        return act(root, request.study, request.tasks, execute)
    except (ValueError, OSError):
        return {
            "status": "rejected",
            "reason": "Check registered study, allowed tasks and local files.",
        }
    except RuntimeError as error:
        # The full exception can contain data from local inputs.
        return {"status": "failed", "reason": str(error).split(" — ")[0]}


def build_api(root: Path):
    from fastapi import Depends, FastAPI, Header, HTTPException
    from fastapi.middleware.trustedhost import TrustedHostMiddleware

    token = os.getenv("HGA_TOKEN")

    def authenticate(authorization: str = Header(default="")):
        if token and not hmac.compare_digest(authorization.encode(), ("Bearer " + token).encode()):
            raise HTTPException(401, "Invalid token")

    api = FastAPI(
        title="Human Genetic Agent", version=__version__, dependencies=[Depends(authenticate)]
    )
    api.add_middleware(
        TrustedHostMiddleware, allowed_hosts=["127.0.0.1", "localhost", "testserver"]
    )

    @api.get("/catalog")
    def list_studies():
        return catalog(root)

    @api.post("/plan")
    def inspect(request: Request):
        return safe_call(root, request, False)

    @api.post("/run")
    def execute(request: Request):
        result = safe_call(root, request, True)
        if result.get("status") != "completed":
            raise HTTPException(422, result)
        return result

    return api


def build_mcp(root: Path):
    from mcp.server.fastmcp import FastMCP

    server = FastMCP("Human Genetic Agent")

    @server.tool()
    def list_studies() -> dict[str, Any]:
        """List registered study IDs, allowed actions and synthetic flags."""
        return catalog(root)

    @server.tool()
    def plan_study(study: str, tasks: list[Task] | None = None) -> dict[str, Any]:
        """Check declared inputs, dependencies and tool availability before execution."""
        return safe_call(root, Request(study=study, tasks=tasks), False)

    @server.tool()
    def run_study(study: str, tasks: list[Task]) -> dict[str, Any]:
        """Execute selected steps locally. Returns aggregate metrics, notes and a local report path."""
        return safe_call(root, Request(study=study, tasks=tasks), True)

    @server.tool()
    def prepare_references(study: str | None = None, question: str | None = None,
                           tasks: list[str] | None = None, build: str | None = None,
                           allow_public_download: bool = False, budget_mib: int = 512) -> dict[str, Any]:
        """Inspect task resources. Enable approved public downloads only on explicit user request."""
        from .references import reference_plan

        try:
            result = reference_plan(root, study_id=study, question=question, tasks=tasks,
                                    build=build, download=allow_public_download, budget_mib=budget_mib)
            for row in result["requirements"]:
                row.pop("path", None)
            for row in result["transfers"]:
                row.pop("error", None)
            return result
        except (ValueError, OSError, RuntimeError):
            return {"status": "rejected", "reason": "Check task, build, registered study, local index and download allowance."}

    return server
