"""Explicit, local opt-in for the official gsMap 1.x CLI."""
import os
import platform
import subprocess
import sys
import venv
from pathlib import Path

VERSION = "1.73.8"
PYPI = "https://pypi.org/simple"
TORCH_CPU = "https://download.pytorch.org/whl/cpu"


def _check_platform():
    if platform.system() != "Linux" or platform.machine().lower() != "x86_64":
        raise RuntimeError("HGA gsMap needs x86-64 Linux. On Windows, use Ubuntu WSL2 on x86-64.")
    if sys.version_info[:2] not in ((3, 11), (3, 12)):
        raise RuntimeError("Run the HGA gsMap commands with Python 3.11 or 3.12.")


def _paths(root: Path):
    # Keep gsMap's NumPy/Torch stack separate from HGA, tensorQTL and Scanpy.
    env_dir = root / ".hga-gsmap" / VERSION / f"py{sys.version_info.major}.{sys.version_info.minor}"
    return env_dir, env_dir / "bin" / "python"


def _env():
    env = os.environ.copy()
    for key in ("PYTHONHOME", "PYTHONPATH", "VIRTUAL_ENV"):
        env.pop(key, None)
    env["MPLBACKEND"] = "Agg"
    return env


def _pip(python: Path, *args: str):
    subprocess.run(
        [str(python), "-I", "-m", "pip", "--isolated", "--disable-pip-version-check", *args],
        env=_env(),
        check=True,
    )


def _cli(python: Path, flags: list[str]):
    return subprocess.run(
        [str(python), "-I", "-m", "gsMap.main", *flags],
        env=_env(),
        check=False,
    ).returncode


def dispatch(root: Path, action: str, flags: list[str]) -> int:
    _check_platform()
    env_dir, python = _paths(root)
    if action == "install":
        try:
            if not python.is_file():
                venv.EnvBuilder(with_pip=True).create(env_dir)
            _pip(python, "install", "--index-url", TORCH_CPU, "torch>=2,<3")
            _pip(python, "install", "--index-url", PYPI, f"gsMap=={VERSION}")
            _pip(python, "check")
        except subprocess.CalledProcessError as error:
            raise RuntimeError(f"gsMap install failed (pip exit {error.returncode}); see the output above.") from error
        return _cli(python, ["--version"])
    if not python.is_file():
        raise RuntimeError("gsMap is not installed in this workspace. Run hga gsmap install first.")
    if action == "check":
        return _cli(python, ["--version"])
    if action != "run":
        raise ValueError(f"Unknown gsMap action: {action}")
    if flags[:1] == ["--"]:
        flags = flags[1:]
    return _cli(python, flags or ["--help"])
