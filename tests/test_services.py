import asyncio
import sys

from fastapi.testclient import TestClient
from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client

from hga.demo import generate, generate_burden
from hga.server import build_api


def test_http_workflow(tmp_path, monkeypatch):
    generate(tmp_path)
    generate_burden(tmp_path)
    monkeypatch.setenv("HGA_TOKEN", "local-test")
    client = TestClient(build_api(tmp_path))
    assert client.get("/catalog").status_code == 401
    client.headers.update({"Authorization": "Bearer local-test"})
    assert "demo" in client.get("/catalog").json()["studies"]
    assert client.post("/plan", json={"study": "demo"}).json()["ready"]
    assert client.post("/run", json={"study": "demo", "tasks": ["cojo"]}).status_code == 422
    assert client.post("/run", json={"study": "demo", "path": "file"}).status_code == 422
    data = client.post("/run", json={"study": "demo", "tasks": ["align"]}).json()
    assert data["metrics"]["align"]["aligned_pairs"] == 38
    assert (tmp_path / data["report"]).is_file()
    data = client.post("/run", json={"study": "demo-burden-cc", "tasks": ["burden"]}).json()
    assert data["metrics"]["burden"]["model"] == "fisher"


def test_stdio_session(tmp_path):
    generate(tmp_path)
    generate_burden(tmp_path)

    async def check():
        params = StdioServerParameters(
            command=sys.executable, args=["-m", "hga", "--root", str(tmp_path), "mcp"]
        )
        async with (
            stdio_client(params) as (reader, writer),
            ClientSession(reader, writer) as client,
        ):
            await client.initialize()
            assert {t.name for t in (await client.list_tools()).tools} == {
                "list_studies",
                "plan_study",
                "prepare_references",
                "run_study",
            }
            refs = await client.call_tool("prepare_references", {"study": "demo"})
            readiness = refs.structuredContent
            assert "convert" in readiness["resolved_tasks"]
            assert readiness["transfers"] == []
            assert all("path" not in row for row in readiness["requirements"])
            resp = await client.call_tool("plan_study", {"study": "demo"})
            assert resp.structuredContent["ready"]
            resp = await client.call_tool("run_study", {"study": "demo", "tasks": ["cis_qtl"]})
            assert resp.structuredContent["metrics"]["cis_qtl"]["tested_pairs"] == 39
            args = {"study": "demo-burden", "tasks": ["burden"]}
            resp = await client.call_tool("plan_study", args)
            assert resp.structuredContent["ready"]
            resp = await client.call_tool("run_study", args)
            assert resp.structuredContent["metrics"]["burden"]["tested_sets"] == 2

    asyncio.run(check())
