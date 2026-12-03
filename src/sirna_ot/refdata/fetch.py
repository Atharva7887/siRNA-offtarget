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
import shutil
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Callable, Iterable

import httpx

from sirna_ot.canonical import sha256_file
from sirna_ot.config import Config, SpeciesRef
from sirna_ot.refdata.manifest import Manifest, ManifestEntry, manifest_path, utc_now_iso
from sirna_ot.refdata.sources import RefFile, resolve_files

#: Generic client identity. Deliberately carries no user, project or contact details.
USER_AGENT = "sirna-ot/0.1 (reference fetcher)"

#: Byte-range size for parallel downloads. Small enough that a slow connection cannot
#: strand the whole transfer behind it; large enough that per-request overhead is noise.
CHUNK_SIZE = 4 << 20

#: Per-chunk retry attempts. A public mirror closes connections occasionally; without
#: retries a single reset discards an entire multi-hundred-MiB transfer.
MAX_ATTEMPTS = 6

ProgressFn = Callable[[str, int, int | None], None]


class ReferenceFetchError(RuntimeError):
    pass


def species_cache_dir(cache_dir: Path, species: str, ref: SpeciesRef) -> Path:
    """One directory per (species, source, release) so pins never collide on disk."""
    return Path(cache_dir) / "refdata" / f"{species}" / f"{ref.source}-{ref.release}"


def _probe(url: str) -> tuple[int | None, bool]:
    """Return (content_length, supports_range) for ``url``."""
    try:
        response = httpx.head(
            url,
            headers={"User-Agent": USER_AGENT},
            follow_redirects=True,
            timeout=60.0,
        )
        response.raise_for_status()
    except httpx.HTTPError:
        return None, False
    length_header = response.headers.get("content-length")
    length = int(length_header) if length_header else None
    accepts = response.headers.get("accept-ranges", "").lower() == "bytes"
    return length, accepts


def _fetch_range(
    url: str,
    start: int,
    end: int,
    path: Path,
    *,
    attempts: int = MAX_ATTEMPTS,
) -> int:
    """Download one byte range to its own part file, with retries.

    Resume: if the part file already holds exactly the expected number of bytes it is
    accepted as-is and no request is made. This is what makes an interrupted transfer
    cheap to restart -- only the chunks that did not finish are refetched.

    Retries matter more than speed here. A public mirror will close a connection
    occasionally, and without this a single reset discards the whole multi-hundred-MiB
    transfer. Retrying one 4 MiB chunk costs seconds.
    """
    expected = end - start + 1
    if path.exists() and path.stat().st_size == expected:
        return 0  # already have it; not counted as newly transferred

    last_error: Exception | None = None
    for attempt in range(attempts):
        if attempt:
            # Exponential backoff, capped. Gives a rate-limiting server room to recover.
            time.sleep(min(2.0 ** attempt, 30.0))
        written = 0
        try:
            headers = {"User-Agent": USER_AGENT, "Range": f"bytes={start}-{end}"}
            with open(path, "wb") as handle:
                with httpx.stream(
                    "GET", url, headers=headers, follow_redirects=True, timeout=120.0
                ) as response:
                    if response.status_code in (429, 503):
                        retry_after = response.headers.get("retry-after")
                        delay = float(retry_after) if (retry_after or "").isdigit() else 15.0
                        time.sleep(min(delay, 60.0))
                        raise httpx.HTTPError(f"server busy ({response.status_code})")
                    response.raise_for_status()
                    if response.status_code != 206:
                        raise ReferenceFetchError(
                            f"server ignored the Range request for {url} "
                            f"(status {response.status_code}); refusing to assemble "
                            "a partial file"
                        )
                    for chunk in response.iter_bytes(chunk_size=1 << 20):
                        handle.write(chunk)
                        written += len(chunk)
            if written != expected:
                raise httpx.HTTPError(
                    f"short read: got {written} bytes, expected {expected}"
                )
            return written
        except (httpx.HTTPError, OSError) as exc:
            last_error = exc
            continue

    raise ReferenceFetchError(
        f"failed to fetch bytes {start}-{end} of {url} after {attempts} attempts: "
        f"{last_error}"
    )


def _download_parallel(
    url: str,
    destination: Path,
    total: int,
    connections: int,
    progress: ProgressFn | None = None,
    chunk_size: int = CHUNK_SIZE,
    attempts: int = MAX_ATTEMPTS,
) -> tuple[str, int]:
    """Download ``url`` as many small byte ranges pulled from a work queue.

    EBI throttles per connection rather than per client, so several ranges in parallel
    are much faster than one stream.

    The ranges are deliberately **small and numerous** rather than one slice per
    connection. With one big slice each, the fast connections finish early and go idle
    while the slowest one tails off alone — measured in practice as a drop from six
    active connections to two, and from ~400 KiB/s back to ~34 KiB/s. A work queue
    keeps every worker busy until the very end, so the straggler is bounded by one
    chunk rather than one sixth of the file.

    Parts are reassembled strictly in index order and the result is hashed as a whole,
    so the output is byte-identical to a serial download regardless of completion order.
    """
    destination.parent.mkdir(parents=True, exist_ok=True)
    jobs = []
    index = 0
    start = 0
    while start < total:
        end = min(start + chunk_size, total) - 1
        jobs.append((index, start, end))
        index += 1
        start = end + 1

    # Deterministic, NOT a temp dir: a restart must find the chunks the previous run
    # already completed. This is the difference between resuming a 300 MiB download
    # and starting it again.
    scratch = destination.parent / f".parts-{destination.name}"
    scratch.mkdir(parents=True, exist_ok=True)
    try:
        parts = {index: scratch / f"part-{index:04d}" for index, _, _ in jobs}
        resumed = sum(
            1
            for index, start, end in jobs
            if parts[index].exists() and parts[index].stat().st_size == end - start + 1
        )
        if resumed:
            print(
                f"  resuming {destination.name}: {resumed}/{len(jobs)} chunks already on disk",
                flush=True,
            )
        done = sum(
            (end - start + 1)
            for index, start, end in jobs
            if parts[index].exists() and parts[index].stat().st_size == end - start + 1
        )
        with ThreadPoolExecutor(max_workers=connections) as pool:
            futures = [
                pool.submit(
                    _fetch_range, url, start, end, parts[index], attempts=attempts
                )
                for index, start, end in jobs
            ]
            for future in as_completed(futures):
                done += future.result()
                if progress:
                    progress(destination.name, min(done, total), total)

        digest = hashlib.sha256()
        size = 0
        fd, tmp_name = tempfile.mkstemp(dir=str(destination.parent), suffix=".tmp")
        try:
            with os.fdopen(fd, "wb") as out:
                for index, _, _ in jobs:  # strict index order, never completion order
                    with open(parts[index], "rb") as part:
                        while chunk := part.read(1 << 20):
                            out.write(chunk)
                            digest.update(chunk)
                            size += len(chunk)
                out.flush()
                os.fsync(out.fileno())
            if size != total:
                raise ReferenceFetchError(
                    f"assembled {size} bytes but the server advertised {total} for {url}"
                )
            os.replace(tmp_name, destination)
        except BaseException:
            Path(tmp_name).unlink(missing_ok=True)
            raise
        # Only now are the parts redundant. On any failure above they are deliberately
        # left in place so the next run resumes rather than restarting.
        shutil.rmtree(scratch, ignore_errors=True)
        return digest.hexdigest(), size
    except BaseException:
        print(
            f"  {destination.name}: keeping {scratch.name} for resume on next run",
            flush=True,
        )
        raise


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

        # Adopt a file that is already on disk but absent from the manifest -- e.g.
        # fetched out of band with a download manager, or copied from a colleague.
        # We hash it ourselves and record it, so provenance is preserved and the
        # pipeline stays reproducible without anyone re-downloading hundreds of MiB.
        # The size is checked against the server first, so a truncated file is not
        # silently adopted.
        if local.exists() and not force and not manifest.has(key, ref_file.role):
            advertised, _ = _probe(ref_file.url)
            actual_size = local.stat().st_size
            if advertised is not None and actual_size == advertised:
                manifest = manifest.with_entry(
                    ManifestEntry(
                        species=key,
                        source=ref.source,
                        release=ref.release,
                        assembly=ref.assembly,
                        role=ref_file.role,
                        filename=ref_file.filename,
                        url=ref_file.url,
                        sha256=sha256_file(local),
                        size_bytes=actual_size,
                        retrieved_utc=utc_now_iso(),
                    )
                )
                print(
                    f"  adopted existing {ref_file.filename} "
                    f"({actual_size / 1048576:.1f} MiB), hashed into the manifest",
                    flush=True,
                )
                manifest.write(path)
                continue
            if advertised is not None:
                print(
                    f"  ignoring {ref_file.filename}: {actual_size} bytes on disk but "
                    f"the server advertises {advertised}; re-downloading",
                    flush=True,
                )

        connections = max(1, int(config.refdata.download_connections))
        checksum = size = None
        if connections > 1:
            total, supports_range = _probe(ref_file.url)
            if total and supports_range:
                checksum, size = _download_parallel(
                    ref_file.url, local, total, connections, progress
                )
        if checksum is None:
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
        # Persist after every file, not just at the end. A multi-file fetch can take
        # an hour; if it dies on the second file, the first one's provenance must
        # already be on disk or the next run cannot tell a complete download from a
        # stray file.
        manifest.write(path)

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
