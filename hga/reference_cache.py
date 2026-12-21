"""Checksum-pinned cache for the package's public reference catalogue."""
import hashlib
import os
import re
import stat
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path
from urllib.parse import urlsplit
from urllib.request import HTTPRedirectHandler, Request, build_opener

_CACHE = ".hga-reference-cache"
_CHUNK = 256 * 1024
_HARD_MAX = 64 * 1024**3
_COMPONENT = re.compile(r"[a-zA-Z0-9][a-zA-Z0-9_.-]{0,99}")
_DOMAIN = re.compile(r"(?:[a-z0-9](?:[a-z0-9-]{0,61}[a-z0-9])?\.)+[a-z][a-z0-9-]{0,62}")
_WINDOWS_DEVICES = re.compile(r"(?:CON|PRN|AUX|NUL|COM[0-9]|LPT[0-9])", re.I)


def _component(value):
    if not _COMPONENT.fullmatch(value) or value.endswith(".") or _WINDOWS_DEVICES.fullmatch(value.split(".")[0]):
        raise ValueError("Unsafe public reference cache name")


def _https_host(url):
    parsed = urlsplit(url)
    if (parsed.scheme != "https" or not _DOMAIN.fullmatch(parsed.hostname or "")
            or parsed.username is not None or parsed.password is not None
            or parsed.port not in (None, 443) or parsed.fragment or "\\" in url):
        raise ValueError("Public reference endpoints must be approved HTTPS URLs")
    return parsed.hostname


@dataclass(frozen=True)
class PublicAsset:
    """A shipped catalogue entry, never user input."""

    asset_id: str
    filename: str
    url: str
    sha256: str
    max_bytes: int
    size_bytes: int | None = None
    redirect_hosts: tuple[str, ...] = ()

    def __post_init__(self):
        _component(self.asset_id)
        _component(self.filename)
        _https_host(self.url)
        if not re.fullmatch(r"[a-f0-9]{64}", self.sha256):
            raise ValueError("Public reference needs a lowercase SHA256 digest")
        if not 0 < self.max_bytes <= _HARD_MAX:
            raise ValueError("Public reference download cap must be 1 byte to 64 GiB")
        if self.size_bytes is not None and not 0 < self.size_bytes <= self.max_bytes:
            raise ValueError("Public reference size is inconsistent with its download cap")
        if any(not _DOMAIN.fullmatch(host) for host in self.redirect_hosts):
            raise ValueError("Invalid approved redirect host")


class _ApprovedRedirects(HTTPRedirectHandler):
    max_redirections = 3
    max_repeats = 1

    def __init__(self, hosts):
        self.hosts = hosts

    def redirect_request(self, req, fp, code, msg, headers, newurl):
        if _https_host(newurl) not in self.hosts:
            raise ValueError("Public reference redirect is not in the approved catalogue")
        return super().redirect_request(req, fp, code, msg, headers, newurl)


class ReferenceCache:
    """Verify or fetch a trusted public asset."""

    def __init__(self, workspace):
        self.workspace = Path(workspace).resolve()
        if not self.workspace.is_dir():
            raise ValueError("Reference workspace must be an existing directory")

    def path(self, asset):
        here = self.workspace
        for component in (_CACHE, asset.asset_id, asset.filename):
            here = here / component
            if here.is_symlink() or here.resolve() != here:
                raise ValueError("Reference cache must not contain redirected paths or symlinks")
        return here

    def status(self, asset):
        path = self.path(asset)
        result = {"asset_id": asset.asset_id, "path": str(path)}
        try:
            st = path.stat()
        except FileNotFoundError:
            return {**result, "status": "missing"}
        if (not stat.S_ISREG(st.st_mode) or not 0 < st.st_size <= asset.max_bytes
                or asset.size_bytes is not None and st.st_size != asset.size_bytes):
            return {**result, "status": "invalid"}
        with path.open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        return {**result, "status": "verified" if digest == asset.sha256 else "invalid"}

    def _open(self, asset):
        hosts = frozenset((_https_host(asset.url), *asset.redirect_hosts))
        req = Request(asset.url, headers={"User-Agent": "HGA-reference-cache", "Accept-Encoding": "identity"})
        return build_opener(_ApprovedRedirects(hosts)).open(req, timeout=20)

    def _download(self, asset, temp):
        total = 0
        digest = hashlib.sha256()
        deadline = time.monotonic() + 900
        with self._open(asset) as response:
            encoding = response.headers.get("Content-Encoding", "identity")
            if encoding.lower() != "identity":
                raise ValueError("Unexpected public reference content encoding")
            length = response.headers.get("Content-Length")
            if length is not None:
                try:
                    length = int(length)
                except ValueError as exc:
                    raise ValueError("Invalid public reference Content-Length") from exc
                if not 0 < length <= asset.max_bytes or asset.size_bytes is not None and length != asset.size_bytes:
                    raise ValueError("Public reference Content-Length is outside the declared limits")
            take = getattr(response, "read1", response.read)
            while True:
                if time.monotonic() > deadline:
                    raise TimeoutError("Public reference download exceeded 15 minutes")
                chunk = take(min(_CHUNK, asset.max_bytes + 1 - total))
                if not chunk:
                    break
                total += len(chunk)
                if total > asset.max_bytes:
                    raise ValueError("Public reference exceeds its download cap")
                temp.write(chunk)
                digest.update(chunk)
        if (not total or length is not None and length != total
                or asset.size_bytes is not None and total != asset.size_bytes
                or digest.hexdigest() != asset.sha256):
            raise ValueError("Public reference size or SHA256 mismatch; cache was not changed")
        temp.flush()
        os.fsync(temp.fileno())

    def ensure(self, asset, *, download=True):
        before = self.status(asset)
        if before["status"] == "invalid":
            raise ValueError("Cached public reference failed verification; move it aside before retrying")
        if before["status"] == "verified" or not download:
            return {**before, "downloaded": False}
        target = self.path(asset)
        target.parent.mkdir(parents=True, exist_ok=True)
        self.path(asset)
        temporary = None
        try:
            with tempfile.NamedTemporaryFile(dir=target.parent, prefix=".part-", delete=False) as f:
                temporary = Path(f.name)
                self._download(asset, f)
            self.path(asset)
            try:
                if os.name == "nt":
                    temporary.rename(target)
                else:
                    os.link(temporary, target)
            except FileExistsError:
                concurrent = self.status(asset)
                if concurrent["status"] == "verified":
                    return {**concurrent, "downloaded": False}
                raise ValueError("A different file appeared in the reference cache; it was not overwritten")
            return {**before, "status": "verified", "downloaded": True}
        finally:
            if temporary is not None:
                temporary.unlink(missing_ok=True)
