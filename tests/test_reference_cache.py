import hashlib
from io import BytesIO

import pytest

from hga.reference_cache import PublicAsset, ReferenceCache, _ApprovedRedirects

DATA = b"public synthetic test reference\n"


class Response(BytesIO):
    def __init__(self, data, headers=None):
        super().__init__(data)
        self.headers = {} if headers is None else headers


def asset(**kwargs):
    conf = dict(asset_id="synthetic-test-v1", filename="synthetic.tsv",
                url="https://source.example.org/synthetic.tsv",
                sha256=hashlib.sha256(DATA).hexdigest(), max_bytes=256)
    conf.update(kwargs)
    return PublicAsset(**conf)


def test_dry_run_and_verified_cache_reuse(tmp_path, monkeypatch):
    cache = ReferenceCache(tmp_path)
    requests = []
    def open_one(spec):
        requests.append(spec.url)
        return Response(DATA, {"Content-Length": str(len(DATA))})
    monkeypatch.setattr(cache, "_open", open_one)
    spec = asset(size_bytes=len(DATA))
    assert cache.ensure(spec, download=False)["status"] == "missing"
    assert not list(tmp_path.iterdir()) and not requests
    first = cache.ensure(spec)
    assert first["status"] == "verified" and first["downloaded"]
    assert cache.path(spec).read_bytes() == DATA
    assert cache.ensure(spec)["downloaded"] is False
    assert requests == [spec.url]


def test_corrupt_existing_cache_is_never_overwritten(tmp_path, monkeypatch):
    cache = ReferenceCache(tmp_path)
    spec = asset()
    path = cache.path(spec)
    path.parent.mkdir(parents=True)
    path.write_bytes(b"manual file")
    monkeypatch.setattr(cache, "_open", lambda _: pytest.fail("network is forbidden"))
    assert cache.status(spec)["status"] == "invalid"
    with pytest.raises(ValueError, match="move it aside"):
        cache.ensure(spec)
    assert path.read_bytes() == b"manual file"


@pytest.mark.parametrize(("body", "spec", "headers", "error"), [
    (b"corrupt", asset(), {}, "SHA256"),
    (b"oversize", asset(max_bytes=4), {}, "download cap"),
    (DATA, asset(), {"Content-Encoding": "gzip"}, "content encoding"),
    (DATA, asset(size_bytes=len(DATA)), {"Content-Length": str(len(DATA) - 1)}, "Content-Length"),
])
def test_bad_downloads_leave_no_cache_or_partial_file(tmp_path, monkeypatch, body, spec, headers, error):
    cache = ReferenceCache(tmp_path)
    monkeypatch.setattr(cache, "_open", lambda _: Response(body, headers))
    with pytest.raises(ValueError, match=error):
        cache.ensure(spec)
    assert cache.status(spec)["status"] == "missing"
    assert not list(cache.path(spec).parent.iterdir())


def test_only_https_approved_references_and_safe_paths():
    for raw in ("file:///etc/passwd", "http://source.example.org/asset",
                "https://127.0.0.1/asset", "https://secrets@source.example.org/asset"):
        with pytest.raises(ValueError, match="HTTPS"):
            asset(url=raw)
    with pytest.raises(ValueError, match="cache name"):
        asset(filename="../payload")
    rules = _ApprovedRedirects({"source.example.org"})
    with pytest.raises(ValueError, match="approved catalogue"):
        rules.redirect_request(None, None, 302, None, None, "https://other.example.org/asset")


def test_cache_path_rejects_symlink(tmp_path):
    outside = tmp_path / "other"
    outside.mkdir()
    ws = tmp_path / "workspace"
    ws.mkdir()
    try:
        (ws / ".hga-reference-cache").symlink_to(outside, target_is_directory=True)
    except OSError:
        pytest.skip("Local symlinks not permitted")
    with pytest.raises(ValueError, match="symlinks"):
        ReferenceCache(ws).status(asset())
