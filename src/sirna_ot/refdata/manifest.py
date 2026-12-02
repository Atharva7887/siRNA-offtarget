"""Reference manifest — the provenance anchor for every downstream artefact (§3.1).

Records source URL, release, SHA256 and retrieval timestamp for each reference file.

Content hash vs provenance
--------------------------
The manifest has two identities, and conflating them would break reproducibility:

``content_hash``
    Covers only what determines the *result*: species, source, release, assembly, role
    and the file's SHA256. It deliberately **excludes** the retrieval timestamp and the
    URL. Re-downloading the same release next week, or fetching it from a mirror, must
    not change the hash — otherwise every artefact would appear to change when nothing
    scientific had.

``retrieved_utc`` / ``url``
    Provenance. Recorded, reported, auditable — but not part of the identity.

Downstream artefacts cite ``content_hash``.
"""

from __future__ import annotations

import datetime as _dt
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Iterable

from sirna_ot.canonical import canonical_json, sha256_text, write_text_atomic

MANIFEST_SCHEMA_VERSION = 1

#: Fields that participate in ``content_hash``, in a fixed order.
_CONTENT_FIELDS = ("species", "source", "release", "assembly", "role", "sha256")


@dataclass(frozen=True, slots=True)
class ManifestEntry:
    species: str
    source: str
    release: str
    assembly: str
    role: str
    filename: str
    url: str
    sha256: str
    size_bytes: int
    retrieved_utc: str

    def content_tuple(self) -> tuple[str, ...]:
        return tuple(str(getattr(self, name)) for name in _CONTENT_FIELDS)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "ManifestEntry":
        return cls(**data)


def utc_now_iso() -> str:
    """Timestamp with second resolution, always UTC, always the same shape."""
    return (
        _dt.datetime.now(_dt.timezone.utc)
        .replace(microsecond=0)
        .isoformat()
        .replace("+00:00", "Z")
    )


@dataclass(frozen=True, slots=True)
class Manifest:
    entries: tuple[ManifestEntry, ...] = ()
    schema_version: int = MANIFEST_SCHEMA_VERSION

    # -- construction ----------------------------------------------------------
    @classmethod
    def build(cls, entries: Iterable[ManifestEntry]) -> "Manifest":
        ordered = tuple(
            sorted(entries, key=lambda e: (e.species, e.role, e.filename))
        )
        seen: set[tuple[str, str]] = set()
        for entry in ordered:
            key = (entry.species, entry.role)
            if key in seen:
                raise ValueError(
                    f"duplicate manifest entry for species={entry.species} role={entry.role}"
                )
            seen.add(key)
        return cls(entries=ordered)

    def with_entry(self, entry: ManifestEntry) -> "Manifest":
        """Return a new manifest with ``entry`` added or replacing its (species, role)."""
        kept = [
            e
            for e in self.entries
            if not (e.species == entry.species and e.role == entry.role)
        ]
        return Manifest.build([*kept, entry])

    # -- identity --------------------------------------------------------------
    @property
    def content_hash(self) -> str:
        """SHA256 over the scientifically meaningful fields only. See module docstring."""
        payload = canonical_json(
            {
                "schema_version": self.schema_version,
                "entries": [list(e.content_tuple()) for e in self.entries],
            }
        )
        return sha256_text(payload)

    def short_hash(self, length: int = 12) -> str:
        return self.content_hash[:length]

    # -- lookup ----------------------------------------------------------------
    def get(self, species: str, role: str) -> ManifestEntry:
        for entry in self.entries:
            if entry.species == species and entry.role == role:
                return entry
        raise KeyError(
            f"manifest has no entry for species={species!r} role={role!r}. "
            "Fetch the reference before running the enumerator."
        )

    def has(self, species: str, role: str) -> bool:
        return any(e.species == species and e.role == role for e in self.entries)

    def for_species(self, species: str) -> list[ManifestEntry]:
        return [e for e in self.entries if e.species == species]

    # -- serialisation ---------------------------------------------------------
    def to_json(self) -> str:
        return canonical_json(
            {
                "schema_version": self.schema_version,
                "content_hash": self.content_hash,
                "entries": [e.to_dict() for e in self.entries],
            }
        )

    @classmethod
    def from_json(cls, text: str) -> "Manifest":
        import json

        data = json.loads(text)
        version = data.get("schema_version")
        if version != MANIFEST_SCHEMA_VERSION:
            raise ValueError(
                f"manifest schema_version {version!r} is not supported by this build "
                f"(expected {MANIFEST_SCHEMA_VERSION}). Re-fetch the references."
            )
        manifest = cls.build(ManifestEntry.from_dict(d) for d in data["entries"])
        recorded = data.get("content_hash")
        if recorded and recorded != manifest.content_hash:
            raise ValueError(
                "manifest content_hash does not match its entries — the file has been "
                f"edited or corrupted (recorded {recorded}, computed {manifest.content_hash})"
            )
        return manifest

    def write(self, path: Path) -> str:
        return write_text_atomic(Path(path), self.to_json())

    @classmethod
    def read(cls, path: Path) -> "Manifest":
        path = Path(path)
        if not path.exists():
            return cls()
        with open(path, "r", encoding="utf-8") as handle:
            return cls.from_json(handle.read())


def manifest_path(cache_dir: Path) -> Path:
    return Path(cache_dir) / "reference_manifest.json"
