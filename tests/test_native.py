from hga import native


def test_native_keeps_upstream_flags_and_paths(tmp_path, monkeypatch):
    monkeypatch.delenv("HGA_LINUX_HOME", raising=False)
    monkeypatch.setattr(native, "executable", lambda name: name)
    called = []
    def launch(argv, cwd, env):
        if native.os.name == "posix":
            assert env.get("APPIMAGE_EXTRACT_AND_RUN")
        called.append((argv, cwd))
        return 3
    monkeypatch.setattr(native.subprocess, "call", launch)
    assert native.run_native("gcta", ["--", "--reml-bivar", "--pheno", "a b.txt"], tmp_path) == 3
    assert native.run_native("osca", ["--", "--moment"], tmp_path) == 3
    assert called == [
        (["gcta64", "--reml-bivar", "--pheno", "a b.txt"], tmp_path.resolve()),
        (["osca", "--moment"], tmp_path.resolve()),
    ]


def test_osca_is_in_pinned_linux_installer():
    from hga.fetch import LINUX
    url, sha256, member = LINUX["osca"]
    assert url.startswith("https://yanglab.westlake.edu.cn/")
    assert len(sha256) == 64
    assert member.endswith("/osca")
