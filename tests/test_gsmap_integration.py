import sys
from unittest.mock import MagicMock

import pytest

from hga import cli, gsmap


def test_workspace_scoped_install_keeps_cpu_pip_and_gsmap_separate(tmp_path, monkeypatch):
    monkeypatch.setattr(gsmap, "_check_platform", lambda: None)
    env, python = gsmap._paths(tmp_path)
    python.parent.mkdir(parents=True)
    python.touch()
    pip = MagicMock()
    native = MagicMock(return_value=0)
    monkeypatch.setattr(gsmap, "_pip", pip)
    monkeypatch.setattr(gsmap, "_cli", native)
    assert gsmap.dispatch(tmp_path, "install", []) == 0
    assert env.is_relative_to(tmp_path)
    assert pip.call_args_list[0].args == (python, "install", "--index-url", gsmap.TORCH_CPU, "torch>=2,<3")
    assert pip.call_args_list[1].args == (python, "install", "--index-url", gsmap.PYPI, f"gsMap=={gsmap.VERSION}")
    assert pip.call_args_list[2].args == (python, "check")
    native.assert_called_once_with(python, ["--version"])


def test_cli_forwards_upstream_arguments_and_exit_status(tmp_path, monkeypatch):
    monkeypatch.setattr(gsmap, "_check_platform", lambda: None)
    _, python = gsmap._paths(tmp_path)
    python.parent.mkdir(parents=True)
    python.touch()
    native = MagicMock(return_value=19)
    monkeypatch.setattr(gsmap, "_cli", native)
    flags = ["quick_mode", "--workdir", "my results"]
    monkeypatch.setattr(sys, "argv", ["hga", "--root", str(tmp_path), "gsmap", "run", "--", *flags])
    assert cli.main() == 19
    native.assert_called_once_with(python, flags)


def test_missing_install_cannot_implicitly_download(tmp_path, monkeypatch):
    monkeypatch.setattr(gsmap, "_check_platform", lambda: None)
    with pytest.raises(RuntimeError, match="hga gsmap install"):
        gsmap.dispatch(tmp_path, "check", [])
