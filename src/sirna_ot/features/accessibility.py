"""Local target accessibility (§6.1, Structure family).

The mechanistic hypothesis worth testing: **a seed site in a structurally occluded
region of a 3' UTR should not repress.** If that holds, accessibility removes false
positives from the ~27% of pairs that carry a site, which is the only part of the
problem `docs/recall_ceiling.md` leaves open to a feature.

Engine behind an interface, deliberately
----------------------------------------
`RNAplfold` is **research-only** under our clearance policy (§5.1), so every entry point
here calls `compliance.require_component`. The `AccessibilityEngine` protocol exists so
that swapping in EternaFold (BSD-3) before anything ships is a config change rather than
a rewrite — that is the whole reason the interface is here rather than a direct
subprocess call.

What RNAplfold computes
-----------------------
For a local folding window `W` and maximum base-pair span `L`, it reports for every
position *i* and length *l* the probability that the `l` nucleotides **ending at** *i*
are all unpaired. That is written to a `_lunp` file: row *i* (1-based), column *l*.

`SeedSite` coordinates are **1-based inclusive** (see its docstring), and `_lunp` rows
are 1-based positions, so the accessibility of a seed site spanning `[start, end]` is the
entry at row **`end`** (not `end + 1`), column `len(site)` — the probability the whole
site is open.

> This sentence previously said `end + 1`, on the false premise that `SeedSite.end` was
> 0-based. The code was fixed in `6e0469f`; this docstring was not, and contradicted it
> until now. The bug was silent because the **same** `+1` was applied on both the
> precompute and the lookup side, so every key resolved and nothing errored — every
> value simply described a window one base 3' of the real site, which at context length
> `l=1` is a different nucleotide entirely. It also dropped any site ending at the final
> base of a UTR, because `end + 1` ran off the sequence. That is why the regression tests
> assert against the planted *site* rather than against the other half of the code.
"""

from __future__ import annotations

import math
import os
import re
import shutil
import subprocess
import tempfile
from collections.abc import Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Protocol, runtime_checkable

from sirna_ot.compliance import require_component

#: Longest `l` RNAplfold is asked for. Bounds both runtime and the `_lunp` width.
DEFAULT_MAX_UNPAIRED = 15

#: Local folding window and maximum pair span. RNAplfold defaults (W=70, L=40) are for
#: generic mRNA; 80/40 is the common choice in miRNA-accessibility work and keeps the
#: window comfortably wider than an 8mer site plus flanks.
DEFAULT_WINDOW = 80
DEFAULT_MAX_SPAN = 40


class AccessibilityError(RuntimeError):
    pass


# --------------------------------------------------------------------------- #
# Profiles
# --------------------------------------------------------------------------- #


@dataclass(frozen=True)
class UnpairedProfile:
    """Per-position unpaired probabilities for one sequence.

    `values[i][l]` is P(the `l` nucleotides ending at 1-based position `i` are unpaired).
    Stored sparsely by row because RNAplfold leaves `NA` wherever `l > i`.
    """

    transcript_id: str
    length: int
    max_unpaired: int
    values: Mapping[int, Mapping[int, float]] = field(default_factory=dict)

    def unpaired(self, end_1based: int, length: int) -> float | None:
        """P(the `length` nt ending at `end_1based` are all unpaired), or None.

        None means *not computed* -- the site runs off the start of the sequence, or
        `length` exceeds `max_unpaired`. It is never silently 0.0: zero would assert the
        region is certainly paired, which is a measurement we did not make.
        """
        if length < 1 or length > self.max_unpaired:
            return None
        row = self.values.get(end_1based)
        if row is None:
            return None
        value = row.get(length)
        if value is None or math.isnan(value):
            return None
        return value


def parse_lunp(text: str, *, transcript_id: str) -> UnpairedProfile:
    """Parse an RNAplfold `_lunp` file."""
    values: dict[int, dict[int, float]] = {}
    max_l = 0
    length = 0
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        try:
            position = int(parts[0])
        except ValueError:
            continue
        row: dict[int, float] = {}
        for offset, token in enumerate(parts[1:], start=1):
            if token == "NA":
                continue
            try:
                row[offset] = float(token)
            except ValueError:
                continue
            max_l = max(max_l, offset)
        if row:
            values[position] = row
        length = max(length, position)
    if not values:
        raise AccessibilityError(
            f"no unpaired probabilities parsed for {transcript_id!r}; RNAplfold may "
            "have failed silently"
        )
    return UnpairedProfile(
        transcript_id=transcript_id,
        length=length,
        max_unpaired=max_l,
        values=values,
    )


# --------------------------------------------------------------------------- #
# Engines
# --------------------------------------------------------------------------- #


@runtime_checkable
class AccessibilityEngine(Protocol):
    """Anything that turns sequences into unpaired-probability profiles."""

    name: str

    def profiles(
        self, sequences: Sequence[tuple[str, str]]
    ) -> Iterator[UnpairedProfile]: ...

    def describe(self) -> dict[str, Any]: ...


_SAFE_ID = re.compile(r"[^A-Za-z0-9_.-]")


def _safe_id(transcript_id: str) -> str:
    """RNAplfold names output files after the FASTA header, so it must be filesystem-safe."""
    return _SAFE_ID.sub("_", transcript_id.split()[0])[:120]


@dataclass(frozen=True)
class RNAplfoldEngine:
    """ViennaRNA `RNAplfold`, run as an arm's-length subprocess in a pinned container.

    **RESEARCH-ONLY.** ViennaRNA's licence bars redistribution for a fee and requires
    contacting the authors before inclusion in a commercial product; its bundled
    `naview.c` is non-commercial outright. Running it ourselves and keeping the output
    internal triggers none of that, which is exactly the distinction §5.1 draws --
    but the output must not reach a deliverable. `require_component` enforces it.

    Mirrors the bowtie2 runner in `enumerate/align.py`: same container discipline, same
    digest pin, because a tag can be re-pushed and reproducibility (principle 4) depends
    on it not being.
    """

    config: Any
    image: str = (
        "quay.io/biocontainers/viennarna@sha256:"
        "a11ba6a328b168e74d30ceedaf2a70ee55a7ae8e0d7a7ed245f0a9b82fff13da"
    )
    runner: str = "docker"
    window: int = DEFAULT_WINDOW
    max_span: int = DEFAULT_MAX_SPAN
    max_unpaired: int = DEFAULT_MAX_UNPAIRED
    no_lonely_pairs: bool = True
    batch_size: int = 200
    name: str = "rnaplfold"

    def __post_init__(self) -> None:
        # Gate 2 of the clearance policy, at the point of use.
        require_component(self.config, "viennarna")

    # -- command ---------------------------------------------------------- #

    def _args(self) -> list[str]:
        args = [
            "RNAplfold",
            "-W", str(self.window),
            "-L", str(self.max_span),
            "-u", str(self.max_unpaired),
        ]
        if self.no_lonely_pairs:
            args.append("--noLP")
        return args

    def _run_batch(self, workdir: Path, fasta: str) -> None:
        command = " ".join(self._args()) + " < in.fa"
        if self.runner == "docker":
            argv = [
                "docker", "run", "--rm",
                "-v", f"{workdir.as_posix()}:/d",
                "-w", "/d",
                self.image,
                "sh", "-c", command,
            ]
        elif self.runner == "native":
            argv = ["sh", "-c", command]
        else:
            raise AccessibilityError(f"unsupported runner {self.runner!r}")

        (workdir / "in.fa").write_text(fasta, encoding="utf-8", newline="\n")
        env = dict(os.environ, MSYS_NO_PATHCONV="1")
        completed = subprocess.run(
            argv,
            cwd=str(workdir) if self.runner == "native" else None,
            capture_output=True,
            text=True,
            env=env,
        )
        if completed.returncode != 0:
            raise AccessibilityError(
                f"RNAplfold failed (exit {completed.returncode}): "
                f"{completed.stderr.strip()[:400]}"
            )

    # -- public ----------------------------------------------------------- #

    def profiles(
        self, sequences: Sequence[tuple[str, str]]
    ) -> Iterator[UnpairedProfile]:
        """Fold sequences in batches, yielding one profile each.

        Batched because container startup (~1.5 s) dwarfs the fold time for a single
        short UTR. Profiles are yielded in input order so a run is reproducible.
        """
        for start in range(0, len(sequences), self.batch_size):
            batch = list(sequences[start : start + self.batch_size])
            if not batch:
                continue
            workdir = Path(tempfile.mkdtemp(prefix="plfold-"))
            try:
                names: dict[str, str] = {}
                lines = []
                for transcript_id, sequence in batch:
                    safe = _safe_id(transcript_id)
                    # Collisions would make two transcripts overwrite one _lunp file.
                    suffix = 0
                    while safe in names:
                        suffix += 1
                        safe = f"{_safe_id(transcript_id)}_{suffix}"
                    names[safe] = transcript_id
                    lines.append(f">{safe}\n{sequence.replace('T', 'U')}\n")
                self._run_batch(workdir, "".join(lines))

                for safe, transcript_id in names.items():
                    path = workdir / f"{safe}_lunp"
                    if not path.exists():
                        raise AccessibilityError(
                            f"RNAplfold produced no output for {transcript_id!r} "
                            f"(expected {path.name})"
                        )
                    yield parse_lunp(
                        path.read_text(encoding="utf-8"), transcript_id=transcript_id
                    )
            finally:
                shutil.rmtree(workdir, ignore_errors=True)

    def describe(self) -> dict[str, Any]:
        return {
            "engine": "ViennaRNA RNAplfold",
            "image": self.image,
            "runner": self.runner,
            "window_W": self.window,
            "max_span_L": self.max_span,
            "max_unpaired_u": self.max_unpaired,
            "no_lonely_pairs": self.no_lonely_pairs,
            "clearance": "RESEARCH-ONLY (ViennaRNA); swap to EternaFold before shipping",
        }


# --------------------------------------------------------------------------- #
# Lookup
# --------------------------------------------------------------------------- #


@dataclass
class AccessibilityLookup:
    """Precomputed accessibility, addressed by (transcript, site end, site length).

    Separating the lookup from the engine is what lets the Structure family be unit
    tested with planted values and lets the expensive fold run once, offline, rather
    than once per (compound, transcript) row -- accessibility is a property of the
    transcript, not of the guide.
    """

    values: dict[tuple[str, int, int], float] = field(default_factory=dict)
    transcripts: set[str] = field(default_factory=set)

    def add_profile(
        self, profile: UnpairedProfile, requests: Iterable[tuple[int, int]]
    ) -> None:
        self.transcripts.add(profile.transcript_id)
        for end_1based, length in requests:
            value = profile.unpaired(end_1based, length)
            if value is not None:
                self.values[(profile.transcript_id, end_1based, length)] = value

    def unpaired(
        self, transcript_id: str, end_1based: int, length: int
    ) -> float | None:
        return self.values.get((transcript_id, end_1based, length))

    def has_transcript(self, transcript_id: str) -> bool:
        """Whether this transcript was folded at all.

        Distinct from a missing value: *not folded* and *folded but that site has no
        entry* are different facts, and the Structure family reports them differently.
        """
        return transcript_id in self.transcripts

    def describe(self) -> dict[str, Any]:
        return {
            "n_transcripts": len(self.transcripts),
            "n_values": len(self.values),
        }

    # -- persistence ------------------------------------------------------ #

    def save(self, path: "Path | str") -> None:
        """Write as a sorted TSV.

        Sorted so the file is byte-identical for the same inputs (principle 4), and TSV
        rather than pickle so a reviewer can read it and so it cannot execute anything
        on load.
        """
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        lines = ["transcript_id\tend_1based\tlength\tunpaired"]
        for (transcript_id, end, length) in sorted(self.values):
            value = self.values[(transcript_id, end, length)]
            lines.append(f"{transcript_id}\t{end}\t{length}\t{value:.6g}")
        # Transcripts folded but contributing no values must still be recorded, or they
        # would read back as "never folded", which means the opposite.
        for transcript_id in sorted(self.transcripts - {k[0] for k in self.values}):
            lines.append(f"{transcript_id}\t-1\t-1\tNA")
        path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")

    @classmethod
    def load(cls, path: "Path | str") -> "AccessibilityLookup":
        lookup = cls()
        with open(path, encoding="utf-8") as handle:
            next(handle, None)
            for line in handle:
                line = line.rstrip("\n")
                if not line:
                    continue
                transcript_id, end, length, value = line.split("\t")
                lookup.transcripts.add(transcript_id)
                if value == "NA":
                    continue
                lookup.values[(transcript_id, int(end), int(length))] = float(value)
        return lookup
