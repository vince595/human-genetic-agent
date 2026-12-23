"""Build private HGA distributables from an explicit source allowlist."""
import argparse
import hashlib
import os
import stat
import subprocess
import sys
import tempfile
import tomllib
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

ROOT = Path(__file__).resolve().parent
FILES = (
    "README.md", "CHANGELOG.md", "pyproject.toml", "start.py", "release.py", "requirements-linux.txt",
    "Dockerfile", "Dockerfile.full", "Dockerfile.singlecell", "compose.yaml", ".dockerignore", ".gitignore",
    ".github/workflows/test.yml", ".github/workflows/native.yml",
)
GLOBS = (
    "hga/*.py", "hga/*.json", "hga/*.R", "tests/test_*.py",
    "docs/*.md", "skills/human-genetic-agent/SKILL.md",
)

def safe_members():
    paths = {ROOT / f for f in FILES}
    for pattern in GLOBS:
        paths.update(ROOT.glob(pattern))
    result = []
    for path in sorted(paths):
        if not path.is_file() or path.is_symlink() or not path.resolve().is_relative_to(ROOT):
            raise ValueError(f"Invalid release source: {path.relative_to(ROOT)}")
        result.append(path)
    return result

def archive_file(archive, path, name):
    entry = ZipInfo(name)
    entry.compress_type = ZIP_DEFLATED
    entry.external_attr = (stat.S_IFREG | 0o644) << 16
    archive.writestr(entry, path.read_bytes())

def build(out):
    version = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]["version"]
    from hga import __version__
    if version != __version__:
        raise ValueError("Package and CLI versions differ")
    wheel_name = f"human_genetic_agent-{version}-py3-none-any.whl"
    source_name = f"HGA-{version}-source.zip"
    out.mkdir(parents=True, exist_ok=True)
    if any((out / item).exists() for item in (wheel_name, source_name, f"HGA-{version}-SHA256SUMS.txt")):
        raise ValueError("A distributable for this version already exists. Choose an empty --out.")
    paths = safe_members()
    with tempfile.TemporaryDirectory(prefix=".build-", dir=out) as path:
        stage = Path(path)
        isolated = stage / "src"
        isolated.mkdir()
        for item in paths:
            target = isolated / item.relative_to(ROOT)
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(item.read_bytes())
        subprocess.run(
            [sys.executable, "-m", "pip", "wheel", "--no-deps", "-w",
             str(stage), str(isolated)], check=True, cwd=isolated,
            env={**os.environ, "SOURCE_DATE_EPOCH": "1700000000"},
        )
        wheel = stage / wheel_name
        bundle = stage / source_name
        with ZipFile(bundle, "w", ZIP_DEFLATED) as archive:
            for source in paths:
                archive_file(archive, source, "HGA/" + source.relative_to(ROOT).as_posix())
            archive_file(archive, wheel, "HGA/dist/" + wheel.name)
        with ZipFile(bundle) as check:
            assert check.testzip() is None and len(check.namelist()) == len(paths) + 1
        with ZipFile(wheel) as check:
            assert check.testzip() is None
            assert all(f"hga/{n}" in check.namelist() for n in ("cohort.py", "population.py", "annotations.py", "pipeline_config.py", "reporting.py", "burden.py", "rvtests.py", "sources.json", "coloc.R", "bench.py", "gsmap.py", "research.py", "regional_plot.py", "spatial_plot.py", "human_alignment.py", "human_vcf.py", "pgx_catalog.py", "references.py", "reference_cache.py", "reference_assets.json",
            "meta.py", "gwama.py", "metasoft.py", "bayes.py", "fastgwa.py", "prs.py",
            "twas.py", "magma.py", "upstream.py"))
        sums = stage / f"HGA-{version}-SHA256SUMS.txt"
        sums.write_text("".join(
            f"{hashlib.sha256(f.read_bytes()).hexdigest()}  {f.name}\n" for f in (bundle, wheel)
        ), encoding="ascii")
        for src in (bundle, wheel, sums):
            src.replace(out / src.name)
    return [source_name, wheel_name, sums.name]

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=ROOT / "dist")
    for name in build(parser.parse_args().out.resolve()):
        print(name)
