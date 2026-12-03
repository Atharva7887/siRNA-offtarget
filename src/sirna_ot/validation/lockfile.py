"""The held-out set is touched exactly once, and the code enforces it (§6.3).

Why a file and not a convention
-------------------------------
"We only looked at the test set once" is unverifiable after the fact, and almost never
true -- the usual path is looking, being disappointed, changing something small, and
looking again. Each peek leaks information and the reported number drifts upward with
no trace in the artefact.

So opening the held-out set writes a durable record: when, by whom, which pipeline
commit, and a fingerprint of the set itself. A second open **raises**, and the error
names the first. Under ICH S13 the audit trail is the deliverable as much as the number.

The lock is deliberately awkward to clear: `release()` requires an explicit reason, and
the full history is retained, so an override is visible in the artefact rather than
erasing the evidence.
"""

from __future__ import annotations

import getpass
import hashlib
import json
import os
from collections.abc import Sequence
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from sirna_ot.canonical import canonical_json, write_text_atomic


class HeldOutLockError(RuntimeError):
    """Raised on a second attempt to open a held-out set."""


def fingerprint(identifiers: Sequence[str]) -> str:
    """Order-independent fingerprint of a held-out set's membership.

    Sorted before hashing so the same set fingerprints identically however it was
    assembled. If the membership changes, this changes -- which is how a quietly
    re-drawn "held-out" set gets caught.
    """
    digest = hashlib.sha256()
    for identifier in sorted(identifiers):
        digest.update(identifier.encode("utf-8"))
        digest.update(b"\x00")
    return digest.hexdigest()[:16]


def _actor() -> str:
    # Local username only, for the local audit trail. Never sent anywhere.
    try:
        return getpass.getuser()
    except Exception:  # pragma: no cover - getuser can fail on odd environments
        return "unknown"


@dataclass(frozen=True)
class LockRecord:
    opened_utc: str
    reason: str
    fingerprint: str
    n_members: int
    actor: str
    pipeline_commit: str | None

    def to_dict(self) -> dict[str, Any]:
        return {
            "opened_utc": self.opened_utc,
            "reason": self.reason,
            "fingerprint": self.fingerprint,
            "n_members": self.n_members,
            "actor": self.actor,
            "pipeline_commit": self.pipeline_commit,
        }


class HeldOutLock:
    """Single-use gate over a held-out set."""

    def __init__(self, path: Path | str, *, pipeline_commit: str | None = None):
        self.path = Path(path)
        self.pipeline_commit = pipeline_commit

    # -- state ------------------------------------------------------------- #

    def _read(self) -> dict[str, Any]:
        if not self.path.exists():
            return {"opens": [], "releases": []}
        data = json.loads(self.path.read_text(encoding="utf-8"))
        if not isinstance(data, dict) or "opens" not in data:
            raise HeldOutLockError(
                f"{self.path} is not a held-out lockfile. Refusing to overwrite it."
            )
        return data

    def _write(self, data: dict[str, Any]) -> None:
        self.path.parent.mkdir(parents=True, exist_ok=True)
        write_text_atomic(self.path, canonical_json(data))

    @property
    def is_open(self) -> bool:
        state = self._read()
        return len(state["opens"]) > len(state["releases"])

    def history(self) -> list[dict[str, Any]]:
        return list(self._read()["opens"])

    # -- the gate ---------------------------------------------------------- #

    def open_once(
        self, identifiers: Sequence[str], *, reason: str
    ) -> LockRecord:
        """Record an opening of the held-out set, or raise if already opened.

        `reason` is mandatory and free text: it is what a reviewer reads to judge
        whether the single look was spent on the final evaluation or squandered.
        """
        if not reason.strip():
            raise HeldOutLockError(
                "opening the held-out set requires a stated reason; it can only be done "
                "once, so the record must say what the one look was spent on"
            )
        state = self._read()
        if len(state["opens"]) > len(state["releases"]):
            first = state["opens"][-1]
            raise HeldOutLockError(
                f"the held-out set was already opened at {first['opened_utc']} by "
                f"{first['actor']} for: {first['reason']!r} (fingerprint "
                f"{first['fingerprint']}, pipeline commit {first['pipeline_commit']}).\n"
                "It may be opened exactly once (§6.3). Evaluate on cross-validation "
                "folds instead, or -- if this is genuinely a new held-out set -- call "
                "release(reason=...) first, which keeps the override in the record."
            )

        current = fingerprint(identifiers)
        for previous in state["opens"]:
            if previous["fingerprint"] == current:
                raise HeldOutLockError(
                    f"this exact held-out set (fingerprint {current}) was already "
                    f"opened at {previous['opened_utc']}. Re-opening it after a release "
                    "would reuse data the pipeline has already seen."
                )

        record = LockRecord(
            opened_utc=datetime.now(timezone.utc).isoformat(timespec="seconds"),
            reason=reason.strip(),
            fingerprint=current,
            n_members=len(set(identifiers)),
            actor=_actor(),
            pipeline_commit=self.pipeline_commit,
        )
        state["opens"].append(record.to_dict())
        self._write(state)
        return record

    def release(self, *, reason: str) -> None:
        """Deliberately clear the lock, keeping the override in the record."""
        if not reason.strip():
            raise HeldOutLockError("releasing the lock requires a stated reason")
        state = self._read()
        if len(state["opens"]) <= len(state["releases"]):
            raise HeldOutLockError("the held-out lock is not currently held")
        state["releases"].append(
            {
                "released_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                "reason": reason.strip(),
                "actor": _actor(),
            }
        )
        self._write(state)

    def assert_unopened(self, identifiers: Sequence[str]) -> None:
        """Check without consuming the single open. For a pre-flight check."""
        current = fingerprint(identifiers)
        for previous in self._read()["opens"]:
            if previous["fingerprint"] == current:
                raise HeldOutLockError(
                    f"held-out set {current} was already opened at "
                    f"{previous['opened_utc']}"
                )


def default_lock_path(reports_dir: Path | str) -> Path:
    return Path(reports_dir) / "heldout.lock.json"
