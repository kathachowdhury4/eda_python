"""Atomic artifact storage port and local filesystem adapter."""
from __future__ import annotations
from typing import Any as _EDAAny
from contextlib import contextmanager
from dataclasses import dataclass
import hashlib
import json
import logging
import os
from pathlib import Path
import shutil
import tempfile
from typing import Any, Iterator, Protocol
from .errors import IntegrityError, PersistenceError, ValidationError
from .observability import emit

class ArtifactWriter(Protocol):
    def write_bytes(self: ArtifactWriter, name: str, data: bytes) -> Path: ...
    def write_json(self: ArtifactWriter, name: str, value: Any) -> Path: ...

def digest(path: str | Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1024*1024), b""):
            h.update(chunk)
    return h.hexdigest()

def atomic_bytes(path: str | Path, data: bytes) -> None:
    """Unique same-directory temporary file, fsync, atomic replacement."""
    p = Path(path)
    temp = None
    try:
        with tempfile.NamedTemporaryFile(dir=p.parent, prefix="."+p.name+".", suffix=".tmp", delete=False) as f:
            temp = Path(f.name)
            f.write(data)
            f.flush()
            os.fsync(f.fileno())
        os.replace(temp, p)
    except OSError as exc:
        raise PersistenceError("Artifact write failed") from exc
    finally:
        if temp is not None:
            try:temp.unlink(missing_ok=True)
            except OSError:emit(logging.WARNING,"artifact_cleanup_failed",error_code="PERSISTENCE_FAILURE")

def atomic_json(path: str | Path, value: Any, *, indent: _EDAAny=None) -> None:
    raw = json.dumps(value, allow_nan=False, indent=indent,
                     separators=(",", ":") if indent is None else None).encode("utf-8")
    atomic_bytes(path, raw)

@dataclass(frozen=True)
class LocalArtifactStore:
    root: Path
    def _path(self: LocalArtifactStore, name: str) -> Path:
        if not isinstance(name, str) or not name or Path(name).name != name or name in (".",".."):
            raise ValidationError("Artifact name must be a single file name")
        return self.root / name
    def write_bytes(self: LocalArtifactStore, name: str, data: bytes) -> Path:
        path = self._path(name)
        atomic_bytes(path, data)
        return path
    def write_json(self: LocalArtifactStore, name: str, value: Any) -> Path:
        path = self._path(name)
        atomic_json(path, value, indent=2)
        return path
    def verify(self: LocalArtifactStore, name: str, expected_sha256: str) -> None:
        if digest(self._path(name)) != expected_sha256:
            raise IntegrityError("Artifact digest mismatch")

@contextmanager
def staged_directory(destination: str | Path) -> Iterator[Path]:
    """Publish complete new directory or remove failed staging, never replace an existing result."""
    final = Path(destination)
    final.parent.mkdir(parents=True, exist_ok=True)
    lock = final.parent / ("."+final.name+".publish.lock")
    fd = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600)
    os.close(fd)
    staging = None
    try:
        if final.exists() or final.is_symlink():
            raise FileExistsError("Destination already exists")
        staging = Path(tempfile.mkdtemp(prefix="."+final.name+".stage-", dir=final.parent))
        yield staging
        if final.exists() or final.is_symlink():
            raise FileExistsError("Destination already exists")
        os.rename(staging, final)
        staging = None
    finally:
        if staging is not None:
            shutil.rmtree(staging, ignore_errors=True)
        try:lock.unlink(missing_ok=True)
        except OSError:emit(logging.WARNING,"artifact_lock_cleanup_failed",error_code="PERSISTENCE_FAILURE")
