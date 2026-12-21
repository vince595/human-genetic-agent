"""Versioned public benchmarks and explicitly requested local tool downloads."""

import hashlib
import json
import platform
import shutil
import sys
import tarfile
import tempfile
import zipfile
from pathlib import Path
from urllib.request import urlopen


def download(url, sha256, destination):
    destination.parent.mkdir(parents=True, exist_ok=True)

    def check(path):
        with path.open("rb") as handle:
            return hashlib.file_digest(handle, "sha256").hexdigest() == sha256

    if destination.exists():
        if not check(destination):
            raise ValueError(f"Unexpected checksum for {destination.name}. Use a clean cache.")
        return destination
    with tempfile.TemporaryDirectory(dir=destination.parent) as scratch:
        tmp = Path(scratch) / "download"
        with urlopen(url, timeout=120) as response, tmp.open("wb") as output:
            shutil.copyfileobj(response, output)
        if not check(tmp):
            raise ValueError(f"Unexpected download checksum for {destination.name}")
        tmp.replace(destination)
    return destination


def public_inputs(root, suite):
    sources = json.loads(Path(__file__).with_name("sources.json").read_bytes())
    required = [
        record
        for record in sources
        if suite == "full" or (suite == "pbmc") == record["name"].startswith("pbmc")
    ]
    from .reference_cache import ReferenceCache
    from .references import _public_asset, registry

    root = root.resolve()
    indexed = {row["filename"]: row for row in registry().values() if row["role"].startswith("bench_")}
    for record in required:
        target = root / "bench-cache" / record["name"]
        if not target.resolve().is_relative_to(root):
            raise ValueError("Public benchmark cache resolves outside the workspace")
        if not target.exists():
            spec = indexed.get(record["name"])
            if not spec or spec["sha256"] != record["sha256"]:
                raise ValueError("Public benchmark file missing from the reference catalogue")
            result = ReferenceCache(root).ensure(_public_asset(spec), download=True)
            target.parent.mkdir(exist_ok=True, parents=True)
            cached = Path(result["path"])
            try:
                target.hardlink_to(cached)
            except OSError:
                if not target.exists():
                    with tempfile.TemporaryDirectory(dir=target.parent) as stage:
                        tmp = Path(stage) / target.name
                        shutil.copyfile(cached, tmp)
                        if not target.exists():
                            tmp.replace(target)
        download(record["url"], record["sha256"], target)
    return required


PLINK = "https://github.com/chrchang/plink-ng/releases/download/"
LINUX = {
    "plink": (
        PLINK + "v1.9.2/plink_linux_x86_64.zip",
        "490115fd8914c68ee8704cae19d23489767ec3a95460f5022408271a720a754b",
        "plink",
    ),
    "plink2": (
        PLINK + "v2.0.0-b.1.6/plink2_linux_x86_64.zip",
        "49de9a7976df188323a4219d94d9857550364de96abf6fba4cab36449b340d8a",
        "plink2",
    ),
    "smr": (
        "https://yanglab.westlake.edu.cn/software/smr/download/smr-1.4.3-linux-x86_64.zip",
        "ee3f1c565d4efcc4f4563e979ca5e3c4bac526c64ede9fdb1fe959911aa8e1b1",
        "smr-1.4.3-linux-x86_64/smr",
    ),
    "osca": (
        "https://yanglab.westlake.edu.cn/software/osca/download/osca-1.22-linux-x86_64.zip",
        "e1f884a95dafd896190b03fcf04dfd2f74ccbee44e167e5e32329e6cbfd0e0cf",
        "osca-1.22-linux-x86_64/osca",
    ),
    "gcta64": (
        "https://yanglab.westlake.edu.cn/software/gcta/bin/gcta-1.95.4-linux-x86_64.zip",
        "336f7cf98a3b588d52ba6ae670a54341e7005645242f0531e97a3deff02eec33",
        "gcta-1.95.4-linux-x86_64/gcta64",
    ),
    "gctb": (
        "https://gctbhub.cloud.edu.au/software/gctb/download/gctb_2.5.5_Linux.zip",
        "ccc2752e1bc0d4a210bd9592d07c44468891677f8b2d5fc0a37aa2119c24c61f",
        "gctb_2.5.5_Linux/gctb",
    ),
}
# OSCA 1.22 embeds Intel MKL 2022.1 but omits two CPU dispatch libraries.
OSCA_MKL = (
    "https://files.pythonhosted.org/packages/fd/13/"
    "1d5966869047ba26f87da6df52447857b486887f7e5d6469a1bb44953639/"
    "mkl-2022.1.0-py2.py3-none-manylinux1_x86_64.whl",
    "a2c6b0978bc2370635c2b9c1ba2bc70ae9756379c9cdd211092010ad832468aa",
)
OSCA_MKL_MEMBERS = {
    "libmkl_def.so.2": "e51f172868416c28e8f17176de7f3e1c2ff7d81016ccb21742cbc84f75a3779b",
    "libmkl_avx2.so.2": "9d91526567e8551c3c0c37ad1cf83beb0c46f16a8160e42ae8e24fa384ef766b",
}
WINDOWS = {
    "plink": (
        PLINK + "v1.9.2/plink_win64.zip",
        "67a6882a735d6a70eab84dfb162136030e9e103e605fcc53172335eef4381df0",
        "plink.exe",
    ),
    "plink2": (
        PLINK + "v2.0.0-b.1.6/plink2_win64.zip",
        "1187355bca6f03ca2d9df1d145e3f940ecd80c91900c50ae66e76b6efa58d9ca",
        "plink2.exe",
    ),
}


def fetch_rvtests():
    """Install a single verified upstream executable only on explicit request."""
    if platform.machine().lower() not in {"x86_64", "amd64"}:
        raise ValueError("Supply a compatible rvtest via HGA_RVTEST")
    if sys.platform == "win32":
        asset, name = "rvtests_windows32.zip", "rvtest.exe"
        sha = "7edeef6aff3518f74721b4e69657177e5a0f8c2e6dceea134dd8783b371b4e5a"
    elif sys.platform == "linux":
        asset, name = "rvtests_linux64.tar.gz", "rvtest"
        sha = "516637f08edeadf0bd7c0277ad2b5badc4e80e416b7c8b5cf4bc1a243405455e"
    else:
        raise ValueError("Supply a compatible rvtest via HGA_RVTEST")
    dest = Path(sys.prefix) / "hga-tools"
    dest.mkdir(exist_ok=True)
    url = "https://github.com/zhanxw/rvtests/releases/download/v2.1.0/" + asset
    with tempfile.TemporaryDirectory(dir=dest) as tmp:
        archive = download(url, sha, Path(tmp) / asset)
        candidate = Path(tmp) / name
        member = "executable/" + name
        if asset.endswith(".zip"):
            with zipfile.ZipFile(archive) as z:
                candidate.write_bytes(z.read(member))
        else:
            with tarfile.open(archive, "r:gz") as tar:
                candidate.write_bytes(tar.extractfile(member).read())
        candidate.chmod(0o755)
        candidate.replace(dest / name)
    return {"rvtest": str(dest / name), "release": "v2.1.0", "archive_sha256": sha}


def fetch_tools(all_tools):
    if platform.machine().lower() not in {"x86_64", "amd64"} or sys.platform not in {
        "linux",
        "win32",
    }:
        raise ValueError("Use the linux/amd64 image or supply native programs via PATH")
    if all_tools and sys.platform != "linux":
        raise ValueError("Use Linux x86_64 for the full suite")
    catalog = WINDOWS if sys.platform == "win32" else LINUX
    dest = Path(sys.prefix) / "hga-tools"
    dest.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest) as tmp:
        for name, (url, sha, member) in catalog.items():
            if not all_tools and name not in WINDOWS:
                continue
            target = dest / Path(member).name
            archive = download(url, sha, Path(tmp) / (name + ".zip"))
            candidate = Path(tmp) / target.name
            with zipfile.ZipFile(archive) as z, z.open(member) as src, candidate.open("wb") as file:
                shutil.copyfileobj(src, file)
            candidate.chmod(0o755)
            candidate.replace(target)
        if all_tools:
            libs = dest / "osca-libs"
            libs.mkdir(exist_ok=True)

            def matches(path, expected):
                if not path.is_file():
                    return False
                with path.open("rb") as handle:
                    return hashlib.file_digest(handle, "sha256").hexdigest() == expected

            missing = {n: h for n, h in OSCA_MKL_MEMBERS.items() if not matches(libs / n, h)}
            if missing:
                wheel = download(*OSCA_MKL, Path(tmp) / "mkl.whl")
                with zipfile.ZipFile(wheel) as z:
                    for name, digest in missing.items():
                        member = "mkl-2022.1.0.data/data/lib/" + name
                        candidate = Path(tmp) / name
                        with z.open(member) as src, candidate.open("wb") as dst:
                            shutil.copyfileobj(src, dst)
                        if not matches(candidate, digest):
                            raise ValueError(f"Unexpected MKL component checksum: {name}")
                        candidate.replace(libs / name)
    return {"directory": str(dest), "tools": sorted(p.name for p in dest.iterdir() if p.is_file())}
