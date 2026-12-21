"""Bootstrap a writable HGA bundle. No system Python environment is modified."""

import os
import shutil
import subprocess
import sys
import tomllib
import venv
from pathlib import Path


def main():
    base = Path(__file__).resolve().parent
    args = sys.argv[1:]
    if args[:1] == ["native"] and os.name == "nt" and (base / ".venv/linux/vmlinuz").is_file():
        os.environ.setdefault("HGA_LINUX_HOME", str(base / ".venv/linux"))
    if args[:1] == ["full"] or args == ["bench", "--suite", "full"]:
        if not shutil.which("docker"):
            raise SystemExit("Install Docker with Compose v2 and enable Linux containers for the full suite.")
        (base/"results").mkdir(exist_ok=True)
        variables = os.environ.copy()
        if hasattr(os,"getuid"):
            variables.setdefault("HGA_UID",str(os.getuid()))
            variables.setdefault("HGA_GID",str(os.getgid()))
        command = ["docker", "compose", "-f", "compose.yaml", "run", "--rm", "--build"]
        if args[:1] == ["full"] and args[1:]:
            return subprocess.call(command + ["hga", *args[1:]], cwd=base, env=variables)
        genetic = subprocess.call(command + ["hga"], cwd=base, env=variables)
        single_cell = subprocess.call(command + ["hga-pbmc"], cwd=base, env=variables)
        return genetic or single_cell
    if sys.version_info < (3,11):  # noqa: UP036
        raise SystemExit("HGA requires Python 3.11 or later. Python 3.12 is recommended.")
    pbmc = args == ["bench", "--suite", "pbmc"]
    if pbmc and sys.version_info < (3,13):
        raise SystemExit("The current Scanpy and AnnData benchmark requires Python 3.13 or later.")
    env = base / (".hga-pbmc-env" if pbmc else ".hga-env")
    interpreter=env/("Scripts/python.exe" if os.name=="nt" else "bin/python")
    if not interpreter.is_file():
        venv.create(env,with_pip=True)
    version = tomllib.loads((base / "pyproject.toml").read_text(encoding="utf-8"))["project"]["version"]
    wheel = base / "dist" / f"human_genetic_agent-{version}-py3-none-any.whl"
    target = wheel if wheel.is_file() else base
    extra = ""
    if args == ["bench","--suite","pbmc"]:
        extra = "singlecell"
    elif args[:2] == ["research", "align-human"]:
        extra = "alignment"
    elif args[:2] == ["research", "cpic"]:
        extra = "pgxindex"
    elif args[:1] == ["plot-spatial"] and any(x.lower().endswith(".h5ad") for x in args[1:]):
        extra = "spatial"
    elif args[:1] in (["api"],["mcp"]):
        extra = "server"
    marker=env/("installed-"+(extra or "core"))
    latest = target.stat().st_mtime if target != base else max(p.stat().st_mtime for p in [base/"pyproject.toml", *base.glob("hga/*.*")])
    if not marker.exists() or marker.stat().st_mtime < latest:
        spec=str(target) + (f"[{extra}]" if extra else "")
        subprocess.run([str(interpreter),"-m","pip","install","--disable-pip-version-check",spec],stdout=sys.stderr,check=True)
        marker.touch()
        (env/"installed-core").touch()

    def call(*parts):
        return subprocess.call([str(interpreter),"-I","-m","hga","--root",str(base/"results"),*parts])

    if args[:1] == ["refs"]:
        (base/"results").mkdir(exist_ok=True)
    if not args:
        args=["run","demo"] if (base/"results/studies/demo.json").exists() else ["demo"]
    if args in (["bench"],["bench","--suite","geuvadis"]):
        suffix=".exe" if os.name=="nt" else ""
        available=all((env/"hga-tools"/(name+suffix)).is_file() or shutil.which(os.getenv("HGA_"+name.upper(),name)) for name in ["plink","plink2"])
        if not available and call("fetch-tools"):
            return 1
    return call(*args)


if __name__=="__main__":
    raise SystemExit(main())
