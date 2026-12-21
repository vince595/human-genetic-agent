"""Explicit, local entry point for the full upstream GCTA and OSCA command lines."""
import base64
import gzip
import io
import os
import re
import shlex
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path, PurePosixPath

from .plan import executable

LINUX_PATHS = {
    "gcta": "gcta-1.95.4-linux-x86_64/gcta64",
    "osca": "osca-1.22-linux-x86_64/osca-1.22-linux-x86_64/osca",
}


def cpio(name, payload=b"", mode=0o100755, device=(0, 0)):
    encoded = name.encode() + b"\0"
    nums = [1, mode, 0, 0, 1, 0, len(payload), 0, 0, *device, len(encoded), 0]
    head = b"070701" + b"".join(f"{i:08x}".encode() for i in nums) + encoded
    return head + b"\0" * (-len(head) % 4) + payload + b"\0" * (-len(payload) % 4)


def run_guest(home, tool, args, job):
    if not job:
        raise ValueError("On Windows, give --job-dir with just the input files for this command")
    image = bytearray()
    for folder in ("dev", "bin", "proc", "tmp", "sys", "job", "result", "lib", "lib64", "usr", "usr/bin", "etc"):
        image.extend(cpio(folder, mode=0o40755))
    image.extend(cpio("dev/console", mode=0o20600, device=(5, 1)))
    image.extend(cpio("bin/busybox", (home / "busybox").read_bytes()))
    image.extend(cpio("bin/sh", b"busybox", 0o120777))
    image.extend(cpio("usr/bin/env", b"/bin/busybox", 0o120777))
    image.extend(cpio(tool, (home / LINUX_PATHS[tool]).read_bytes()))
    for path in (home / "deblib").iterdir():
        if tool != "osca" and path.name.startswith("libmkl_"):
            continue
        if path.name == "bash":
            image.extend(cpio("bin/bash", path.read_bytes()))
        elif ".so" in path.name and not path.name.endswith(".py"):
            name = re.sub(r"(\.so\.\d+)\..*$", r"\1", path.name)
            folder = "lib64" if name.startswith("ld-linux") else "lib"
            image.extend(cpio(f"{folder}/{name}", path.read_bytes()))
    size = 0
    for count, path in enumerate(sorted(job.rglob("*")), 1):
        if (count > 5000 or path.is_symlink() or getattr(path, "is_junction", lambda: False)()
                or not path.resolve().is_relative_to(job)):
            raise ValueError("Use a small, dedicated job directory without links")
        name = "job/" + path.relative_to(job).as_posix()
        if path.is_dir():
            image.extend(cpio(name, mode=0o40755))
        elif path.is_file():
            size += path.stat().st_size
            if size > 128 * 1024**2:
                raise ValueError("Windows local test limit is 128 MiB; use native Linux for larger jobs")
            image.extend(cpio(name, path.read_bytes(), 0o100644))
    args = list(args)
    if args.count("--out") > 1:
        raise ValueError("Use at most one --out")
    if "--out" in args:
        i = args.index("--out") + 1
        if i == len(args) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", args[i]):
            raise ValueError("Use a simple --out filename prefix")
        args[i] = "../result/" + args[i]
    else:
        args += ["--out", "../result/" + tool]
    script = f"""#!/bin/sh
/bin/busybox --install -s /bin
export PATH=/bin:/usr/bin LD_LIBRARY_PATH=/lib OMP_NUM_THREADS=1 APPIMAGE_EXTRACT_AND_RUN=1
mount -t proc proc /proc
mount -t sysfs sys /sys
mount -t devtmpfs dev /dev
cd /job
/{tool} {shlex.join(args)}
code=$?
cd /
echo HGA_NATIVE_EXIT:$code
echo HGA_NATIVE_RESULT_BEGIN
tar czf - result | base64
echo HGA_NATIVE_RESULT_END
poweroff -f
"""
    image.extend(cpio("init", script.encode()))
    image.extend(cpio("TRAILER!!!", mode=0))
    with tempfile.TemporaryDirectory(dir=home) as d:
        initrd, log = Path(d) / "initrd", Path(d) / "console.log"
        initrd.write_bytes(gzip.compress(image, compresslevel=1))
        command = [str(home / "qemu/qemu-system-x86_64.exe"), "-L", str(home / "qemu/share"),
                   "-cpu", "max", "-m", "1536", "-no-reboot", "-display", "none", "-nic", "none",
                   "-serial", "file:" + str(log), "-kernel", str(home / "vmlinuz"),
                   "-initrd", str(initrd), "-append", "console=ttyS0 panic=1 quiet"]
        try:
            subprocess.run(command, timeout=300, check=True)
        except subprocess.TimeoutExpired as exc:
            raise RuntimeError("Windows Linux runner timed out; use native Linux for this job") from exc
        output = log.read_text(errors="replace")
    head, marker, tail = output.partition("HGA_NATIVE_RESULT_BEGIN")
    print(head, end="")
    result = re.search(r"^HGA_NATIVE_EXIT:(\d+)$", head, flags=re.M)
    if not result or not marker or "HGA_NATIVE_RESULT_END" not in tail:
        raise RuntimeError("Linux tool did not return a complete result")
    if int(result[1]):
        return int(result[1])
    data = base64.b64decode(tail.split("HGA_NATIVE_RESULT_END", 1)[0])
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as archive:
        outputs = []
        for entry in archive:
            if entry.isdir():
                continue
            path = PurePosixPath(entry.name)
            if (not entry.isfile() or len(path.parts) != 2 or path.parts[0] != "result"
                    or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", path.name)):
                raise ValueError("Unexpected result path")
            target = job / path.name
            if target.exists() or target.is_symlink() or target in [x[0] for x in outputs]:
                raise ValueError(f"Refusing to overwrite {path.name}; choose another --out")
            outputs.append((target, entry))
        for target, entry in outputs:
            with target.open("xb") as handle:
                handle.write(archive.extractfile(entry).read())
    return 0


def run_native(tool, args, job=None):
    if args[:1] == ["--"]:
        args = args[1:]
    if not args:
        raise ValueError("Provide the official tool arguments after --")
    job = job.resolve(strict=True) if job else None
    if job is not None and not job.is_dir():
        raise ValueError("--job-dir must be a directory")
    if os.name == "nt" and os.getenv("HGA_LINUX_HOME"):
        return run_guest(Path(os.environ["HGA_LINUX_HOME"]).resolve(), tool, args, job)
    program = executable("gcta64" if tool == "gcta" else "osca")
    if not program:
        raise ValueError(f"{tool} not found; on Linux run hga fetch-tools --full")
    env = os.environ.copy()
    if os.name == "posix":
        env.setdefault("APPIMAGE_EXTRACT_AND_RUN", "1")
        if tool == "osca":
            libs = Path(sys.prefix) / "hga-tools" / "osca-libs"
            if libs.is_dir():
                existing = env.get("LD_LIBRARY_PATH")
                env["LD_LIBRARY_PATH"] = str(libs) + (os.pathsep + existing if existing else "")
    return subprocess.call([program, *args], cwd=job, env=env)

