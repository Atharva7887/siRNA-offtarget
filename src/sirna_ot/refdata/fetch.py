"""Pinned, checksum-verified reference acquisition (§3.1).

Downloads are streamed to a temp file, hashed while writing, and atomically renamed.
A file already present whose SHA256 matches the manifest is not re-downloaded.

There is no "latest" anywhere: the release comes from config, and ``SpeciesRef``
rejects the string "latest" outright.
"""

from __future__ import annotations

import gzip
import hashlib
import os
import tempfile
from pathlib import Path
from typing import Callable, Iterable

import httpx

from sirna_ot.canonical import sha256_file
from sirna_ot.config import Config, SpeciesRef
from sirna_ot.refdata.manifest import Manifest, ManifestEntry, manifest_path, utc_now_iso
from sirna_ot.refdata.sources import RefFile, resolve_files

#: Generic client identity. Deliberately carries no user, project or contact details.
USER_AGENT = "sirna-ot/0.1 (reference fetcher)"

ProgressFn = Callable[[str, int, int | None], None]


class ReferenceFetchError(RuntimeError):
    pass


def species_cache_dir(cache_dir: Path, species: str, ref: SpeciesRef) -> Path:
    """One directory per (species, source, release) so pins never collide on disk."""
    return Path(cache_dir) / "refdata" / f"{species}" / f"{ref.source}-{ref.release}"


def _download(url: str, destination: Path, progress: ProgressFn | None = None) -> tuple[str, int]:
    """Stream ``url`` to ``destination``. Returns (sha256, size_bytes)."""
    destination.parent.mkdir(parents=True, exist_ok=True)
    digest = hashlib.sha256()
    size = 0
    fd, tmp_name = tempfile.mkstemp(dir=str(destination.parent), suffix=".part")
    try:
        with os.fdopen(fd, "wb") as handle:
            headers = {"User-Agent": USER_AGENT}
            with httpx.stream(
                "GET", url, headers=headers, follow_redirects=True, timeout=120.0
            ) as response:
                response.raise_for_status()
                total_header = response.headers.get("content-length")
                total = int(total_header) if total_header else None
                for chunk in response.iter_bytes(chunk_size=1 << 20):
                    handle.write(chunk)
                    digest.update(chunk)
                    size += len(chunk)
                    if progress:
                        progress(destination.name, size, total)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(tmp_name, destination)
    except BaseException:
        Path(tmp_name).unlink(missing_ok=True)
        raise
    return digest.hexdigest(), size


def fetch_species(
    config: Config,
    species: str | None = None,
    *,
    roles: Iterable[str] | None = None,
    include_optional: bool = False,
    force: bool = False,
    progress: ProgressFn | None = None,
) -> Manifest:
    """Fetch the reference files for one species and update the manifest on disk.

    Returns the full manifest (all species), not just this one.
    """
    key, ref = config.species(species)
    cache_dir = Path(config.paths.cache_dir)
    path = manifest_path(cache_dir)
    manifest = Manifest.read(path)

    wanted = set(roles) if roles else None
    target_dir = species_cache_dir(cache_dir, key, ref)

    for ref_file in resolve_files(ref):
        if wanted is not None and ref_file.role not in wanted:
            continue
        if wanted is None and not ref_file.required and not include_optional:
            continue

        local = target_dir / ref_file.filename
        reuse = (
            not force
            and local.exists()
            and manifest.has(key, ref_file.role)
            and manifest.get(key, ref_file.role).sha256 == sha256_file(local)
        )
        if reuse:
            continue

        checksum, size = _download(ref_file.url, local, progress)
        manifest = manifest.with_entry(
            ManifestEntry(
                species=key,
                source=ref.source,
                release=ref.release,
                assembly=ref.assembly,
                role=ref_file.role,
                filename=ref_file.filename,
                url=ref_file.url,
                sha256=checksum,
                size_bytes=size,
                retrieved_utc=utc_now_iso(),
            )
        )

    manifest.write(path)
    return manifest


def verify(config: Config, species: str | None = None) -> list[str]:
    """Re-hash cached files against the manifest. Returns a list of problems (empty = OK)."""
    key, ref = config.species(species)
    cache_dir = Path(config.paths.cache_dir)
    manifest = Manifest.read(manifest_path(cache_dir))
    target_dir = species_cache_dir(cache_dir, key, ref)

    problems: list[str] = []
    entries = manifest.for_species(key)
    if not entries:
        return [f"no manifest entries for species {key!r}; nothing has been fetched"]

    for entry in entries:
        local = target_dir / entry.filename
        if not local.exists():
            problems.append(f"missing file: {local}")
            continue
        actual = sha256_file(local)
        if actual != entry.sha256:
            problems.append(
                f"checksum mismatch for {entry.filename}: "
                f"manifest {entry.sha256[:12]}... on disk {actual[:12]}..."
            )
    return problems


def local_path(config: Config, species: str, role: str) -> Path:
    """Resolve the on-disk path of a fetched reference file, failing loudly if absent."""
    key, ref = config.species(species)
    manifest = Manifest.read(manifest_path(Path(config.paths.cache_dir)))
    entry = manifest.get(key, role)
    path = species_cache_dir(Path(config.paths.cache_dir), key, ref) / entry.filename
    if not path.exists():
        raise ReferenceFetchError(
            f"{path} is recorded in the manifest but missing on disk. "
            "Re-run the fetch step."
        )
    return path


def open_maybe_gzip(path: Path):
    """Open a text handle, transparently handling .gz. Always LF-normalised on read."""
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", newline=None)
    return open(path, "r", encoding="utf-8", newline=None)
