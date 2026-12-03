"""Near-perfect-match search over full transcripts (§3.3).

Runs bowtie2 as a **separate process** (container by default) and converts its SAM
output into candidate sites carrying full alignment geometry.

Orientation — why ``--nofw``
---------------------------
A guide binds its target by complementarity, so a binding site is a place where
``reverse_complement(guide)`` occurs in the transcript. In bowtie2 terms that is a
*reverse-strand* alignment of the guide read. ``--nofw`` tells bowtie2 not to attempt
forward alignments at all, so every reported hit is a genuine hybridisation site rather
than an incidental sequence identity. Both strands are still assessed — but each is
assessed as its own query (§3.3), not by flipping orientation.

Coordinates — why we re-map
---------------------------
For a reverse-strand alignment, SAM prints ``SEQ`` as the reverse complement of the
read. Every mismatch position bowtie2 reports is therefore in *alignment* space, which
runs 3'->5' along the guide. Reporting those numbers directly would silently reverse
every position — a seed-region mismatch would appear to be at the 3' end. All positions
emitted by this module are re-mapped to **guide 5'->3', 1-based**.

Wobbles
-------
bowtie2 has no concept of G:U pairing, so a wobble arrives as an ordinary mismatch. We
reclassify each mismatched column by the actual duplex pair and record wobbles
separately, naming which strand carries the G. Because bowtie2 still *charges* a
mismatch penalty for them, the score budget includes a configurable wobble allowance;
otherwise wobble-rich real off-targets would fall below the alignment threshold and
never be reported at all.
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Sequence

from sirna_ot.canonical import write_text_atomic
from sirna_ot.config import Bowtie2Config, Config
from sirna_ot.enumerate.sites import Bulge, CandidateSite, Mismatch, Query, Wobble
from sirna_ot.nucleic import classify_pair, complement, normalise

_CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
_MD_RE = re.compile(r"(\d+)|(\^[A-Za-z]+)|([A-Za-z])")

FLAG_UNMAPPED = 0x4
FLAG_REVERSE = 0x10
FLAG_SECONDARY = 0x100
FLAG_SUPPLEMENTARY = 0x800


class AlignerError(RuntimeError):
    pass


# --------------------------------------------------------------------------- runners


def _to_wsl_path(path: Path) -> str:
    resolved = Path(path).resolve()
    drive = resolved.drive.rstrip(":").lower()
    rest = str(resolved)[len(resolved.drive) :].replace("\\", "/")
    return f"/mnt/{drive}{rest}"


@dataclass(frozen=True, slots=True)
class Bowtie2Runner:
    """Builds the command line for one bowtie2 invocation under a chosen runner."""

    config: Bowtie2Config
    workdir: Path

    def describe(self) -> str:
        if self.config.runner == "docker":
            return f"docker {self.config.reference}"
        return self.config.runner

    def command(self, tool: str, args: Sequence[str]) -> list[str]:
        work = Path(self.workdir).resolve()
        if self.config.runner == "docker":
            return [
                "docker",
                "run",
                "--rm",
                "--network",
                "none",  # the aligner needs no network; deny it one
                "-v",
                f"{work}:/work",
                "-w",
                "/work",
                self.config.reference,
                tool,
                *args,
            ]
        if self.config.runner == "wsl":
            return [
                "wsl.exe",
                "--cd",
                _to_wsl_path(work),
                "--",
                tool,
                *args,
            ]
        if self.config.runner == "native":
            if shutil.which(tool) is None:
                raise AlignerError(
                    f"{tool} is not on PATH and runner is 'native'. "
                    "Install bowtie2 or set enumeration.near_match.bowtie2.runner to 'docker'."
                )
            return [tool, *args]
        raise AlignerError(f"unknown runner {self.config.runner!r}")

    def run(self, tool: str, args: Sequence[str]) -> subprocess.CompletedProcess:
        command = self.command(tool, args)
        try:
            completed = subprocess.run(
                command, capture_output=True, text=True, cwd=str(self.workdir)
            )
        except FileNotFoundError as exc:
            raise AlignerError(
                f"could not launch {command[0]!r} ({exc}). "
                f"Runner is {self.config.runner!r}."
            ) from exc
        if completed.returncode != 0:
            raise AlignerError(
                f"{tool} failed with exit code {completed.returncode}\n"
                f"command: {' '.join(command)}\n"
                f"stderr:\n{completed.stderr.strip()}"
            )
        return completed

    def preflight(self) -> str:
        """Verify the aligner is reachable and return its reported version."""
        completed = self.run("bowtie2", ["--version"])
        first = (completed.stdout or completed.stderr).strip().splitlines()
        return first[0] if first else "unknown"


# ------------------------------------------------------------------ SAM/MD parsing


def parse_cigar(cigar: str) -> list[tuple[int, str]]:
    if cigar == "*":
        return []
    ops = [(int(n), op) for n, op in _CIGAR_RE.findall(cigar)]
    if sum(len(f"{n}{op}") for n, op in ops) != len(cigar):
        raise ValueError(f"malformed CIGAR: {cigar!r}")
    return ops


def parse_md(md: str) -> list[tuple[str, object]]:
    """Tokenise an MD:Z string into ('match', n) / ('mismatch', base) / ('del', bases)."""
    tokens: list[tuple[str, object]] = []
    consumed = 0
    for match in _MD_RE.finditer(md):
        consumed += len(match.group(0))
        if match.group(1) is not None:
            count = int(match.group(1))
            if count:
                tokens.append(("match", count))
        elif match.group(2) is not None:
            tokens.append(("del", match.group(2)[1:].upper()))
        else:
            tokens.append(("mismatch", match.group(3).upper()))
    if consumed != len(md):
        raise ValueError(f"malformed MD:Z: {md!r}")
    return tokens


@dataclass(frozen=True, slots=True)
class AlignmentGeometry:
    mismatches: tuple[Mismatch, ...]
    wobbles: tuple[Wobble, ...]
    bulges: tuple[Bulge, ...]
    ref_start: int  # 1-based inclusive
    ref_end: int  # 1-based inclusive


def geometry_from_alignment(
    *,
    seq: str,
    cigar: str,
    md: str,
    pos: int,
    reverse: bool,
) -> AlignmentGeometry:
    """Convert one SAM alignment into duplex geometry in guide coordinates.

    ``seq`` is the SAM SEQ field (already reverse-complemented by the aligner when
    ``reverse`` is true). ``pos`` is the 1-based leftmost reference position.
    """
    cigar_ops = parse_cigar(cigar)
    md_tokens = parse_md(md)

    read_length = len(seq)
    read_idx = 0
    ref_pos = pos
    md_index = 0
    pending_match = 0

    mismatches: list[Mismatch] = []
    wobbles: list[Wobble] = []
    bulges: list[Bulge] = []

    def guide_position(index: int) -> int:
        # Alignment space runs 3'->5' along the guide for a reverse-strand hit.
        return (read_length - index) if reverse else (index + 1)

    def guide_base_at(index: int) -> str:
        printed = seq[index]
        # SEQ holds revcomp(guide) for a reverse hit, so undo the complement.
        return complement(printed) if reverse else printed

    def next_md():
        nonlocal md_index, pending_match
        if pending_match:
            value, pending_match = pending_match, 0
            return ("match", value)
        if md_index >= len(md_tokens):
            return None
        token = md_tokens[md_index]
        md_index += 1
        return token

    for length, op in cigar_ops:
        if op in ("M", "=", "X"):
            remaining = length
            while remaining > 0:
                token = next_md()
                if token is None:
                    raise ValueError("MD:Z ended before CIGAR was consumed")
                kind, value = token
                if kind == "match":
                    take = min(int(value), remaining)
                    leftover = int(value) - take
                    if leftover:
                        pending_match = leftover
                    read_idx += take
                    ref_pos += take
                    remaining -= take
                elif kind == "mismatch":
                    target_base = str(value)
                    guide_base = guide_base_at(read_idx)
                    position = guide_position(read_idx)
                    pair = classify_pair(guide_base, target_base)
                    if pair == "mismatch":
                        mismatches.append(
                            Mismatch(position, guide_base, target_base)
                        )
                    elif pair != "WC":
                        wobbles.append(
                            Wobble(position, guide_base, target_base, pair)
                        )
                    read_idx += 1
                    ref_pos += 1
                    remaining -= 1
                else:  # a deletion token cannot appear inside an M run
                    raise ValueError("unexpected MD deletion inside an aligned run")
        elif op == "I":
            # Extra bases in the read relative to the target: a guide-side bulge.
            bulges.append(Bulge(guide_position(read_idx), "guide", length))
            read_idx += length
        elif op == "D":
            token = next_md()
            if token is None or token[0] != "del":
                raise ValueError("CIGAR deletion without a matching MD deletion token")
            # Target bases with no partner in the guide: a target-side bulge. These are
            # the ones Penso-Dolfin et al. found enriched among real off-targets.
            bulges.append(Bulge(guide_position(read_idx), "target", length))
            ref_pos += length
        elif op in ("S", "H"):
            if op == "S":
                read_idx += length
        elif op == "N":
            ref_pos += length
        else:
            raise ValueError(f"unsupported CIGAR operation {op!r}")

    order = lambda item: item.guide_position  # noqa: E731
    return AlignmentGeometry(
        mismatches=tuple(sorted(mismatches, key=order)),
        wobbles=tuple(sorted(wobbles, key=order)),
        bulges=tuple(sorted(bulges, key=order)),
        ref_start=pos,
        ref_end=ref_pos - 1,
    )


def parse_reference_name(name: str) -> tuple[str, str, str]:
    """Split a FASTA reference name into (transcript_id, gene_id, gene_name).

    GENCODE reference names are the full pipe-delimited header, which carries the gene
    identifiers directly. Ensembl names are a bare transcript id.
    """
    if "|" in name:
        fields = name.split("|")
        transcript_id = fields[0]
        gene_id = fields[1] if len(fields) > 1 else ""
        gene_name = fields[5] if len(fields) > 5 else ""
        return transcript_id, gene_id, gene_name
    return name, "", ""


# ------------------------------------------------------------------- orchestration


def score_budget(
    max_mismatches: int,
    *,
    wobble_budget: int,
    allow_bulges: bool,
    max_bulge_length: int,
    mismatch_penalty: int = 6,
    gap_open: int = 5,
    gap_extend: int = 3,
) -> int:
    """Penalty budget passed to ``--score-min``.

    Includes a wobble allowance because bowtie2 charges wobbles as mismatches; the real
    limits are enforced afterwards by :func:`geometry_from_alignment` plus filtering.
    """
    budget = (max_mismatches + wobble_budget) * mismatch_penalty
    if allow_bulges:
        budget += gap_open + gap_extend * max_bulge_length
    return budget


def write_query_fasta(path: Path, queries: Iterable[tuple[str, str]]) -> None:
    text = "".join(f">{name}\n{seq}\n" for name, seq in queries)
    write_text_atomic(Path(path), text)


class IndexLockedError(AlignerError):
    """Raised when another process is already building this index."""


def _acquire_index_lock(workdir: Path, index_prefix: str) -> Path:
    """Take an exclusive lock on one index prefix.

    Without this, two processes can run ``bowtie2-build`` against the same prefix in
    the same directory and interleave their writes. Observed in practice: an orphaned
    watcher and a fresh one both started a build, producing two containers writing the
    same ``.bt2.tmp`` files. The result is a silently corrupt index, which is far worse
    than a clear refusal.
    """
    lock_path = workdir / f"{index_prefix}.build.lock"
    try:
        fd = os.open(str(lock_path), os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    except FileExistsError:
        age = None
        try:
            age = time.time() - lock_path.stat().st_mtime
        except OSError:
            pass
        raise IndexLockedError(
            f"another process is building the index {index_prefix!r} in {workdir} "
            f"(lock held{f' for {age:.0f}s' if age is not None else ''}). "
            f"If no build is running, delete {lock_path} and retry."
        ) from None
    with os.fdopen(fd, "w") as handle:
        handle.write(f"pid={os.getpid()} started={time.time():.0f}\n")
    return lock_path


def build_index(
    runner: Bowtie2Runner,
    fasta: Path,
    index_prefix: str,
    *,
    force: bool = False,
) -> Path:
    """Build a bowtie2 index inside the runner's working directory.

    Guarded by an exclusive lock: concurrent builds of the same prefix corrupt it.
    """
    workdir = Path(runner.workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    marker = workdir / f"{index_prefix}.1.bt2"
    marker_large = workdir / f"{index_prefix}.1.bt2l"
    if (marker.exists() or marker_large.exists()) and not force:
        return workdir / index_prefix

    lock_path = _acquire_index_lock(workdir, index_prefix)
    try:
        # Re-check under the lock: another process may have finished while we waited.
        if (marker.exists() or marker_large.exists()) and not force:
            return workdir / index_prefix
        # Clear any partial output from an interrupted build; bowtie2-build will not
        # resume from .tmp files and stale ones only waste disk.
        for stale in workdir.glob(f"{index_prefix}.*.bt2*.tmp"):
            stale.unlink(missing_ok=True)

        fasta = Path(fasta)
        local_fasta = workdir / fasta.name
        if fasta.resolve() != local_fasta.resolve():
            shutil.copyfile(fasta, local_fasta)
        runner.run(
            "bowtie2-build",
            [
                "--threads",
                str(runner.config.build_threads),
                "-q",
                local_fasta.name,
                index_prefix,
            ],
        )
        return workdir / index_prefix
    finally:
        lock_path.unlink(missing_ok=True)


def run_bowtie2(
    runner: Bowtie2Runner,
    *,
    index_prefix: str,
    query_fasta: Path,
    sam_name: str,
    max_mismatches: int,
    wobble_budget: int,
    allow_bulges: bool,
    max_bulge_length: int,
) -> Path:
    budget = score_budget(
        max_mismatches,
        wobble_budget=wobble_budget,
        allow_bulges=allow_bulges,
        max_bulge_length=max_bulge_length,
    )
    cfg = runner.config
    args = [
        "-x", index_prefix,
        "-U", Path(query_fasta).name,
        "-S", sam_name,
        "-f",
        "--end-to-end",
        "--nofw",            # hybridisation sites only; see module docstring
        "-a",                # report every alignment, not the best one
        "--no-unal",
        "--ignore-quals",
        "--mp", "6,6",       # constant mismatch penalty, so the budget is exact
        "-L", str(cfg.seed_length),
        "-N", str(cfg.seed_mismatches),
        "-i", cfg.seed_interval,
        "-D", str(cfg.effort_D),
        "-R", str(cfg.effort_R),
        "--score-min", f"L,-{budget},0",
        "--threads", str(cfg.threads),
        "--seed", str(cfg.seed),
    ]
    if not allow_bulges:
        # Make gaps unaffordable rather than relying on the budget alone.
        args += ["--rdg", "1000,1000", "--rfg", "1000,1000"]
    runner.run("bowtie2", args)
    return Path(runner.workdir) / sam_name


def parse_sam_to_candidates(
    sam_path: Path,
    *,
    species: str,
    query_strand: dict[str, tuple[str, str]],
    max_mismatches: int,
    max_bulges: int,
    max_bulge_length: int,
) -> list[CandidateSite]:
    """Convert a SAM file into filtered candidate sites.

    ``query_strand`` maps the FASTA query name to (query_id, assessed_strand).
    """
    candidates: list[CandidateSite] = []
    with open(sam_path, "r", encoding="utf-8", newline=None) as handle:
        for line in handle:
            if not line or line.startswith("@"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 11:
                continue
            qname, flag_s, rname, pos_s, _mapq, cigar = fields[:6]
            seq = fields[9]
            flag = int(flag_s)
            if flag & FLAG_UNMAPPED:
                continue
            tags = {}
            for tag in fields[11:]:
                parts = tag.split(":", 2)
                if len(parts) == 3:
                    tags[parts[0]] = parts[2]
            md = tags.get("MD")
            if md is None:
                raise AlignerError(
                    f"SAM record for {qname} has no MD:Z tag; cannot recover mismatch "
                    "geometry. This indicates an unexpected aligner build."
                )

            geometry = geometry_from_alignment(
                seq=seq,
                cigar=cigar,
                md=md,
                pos=int(pos_s),
                reverse=bool(flag & FLAG_REVERSE),
            )
            if len(geometry.mismatches) > max_mismatches:
                continue
            if len(geometry.bulges) > max_bulges:
                continue
            if any(b.length > max_bulge_length for b in geometry.bulges):
                continue

            transcript_id, gene_id, gene_name = parse_reference_name(rname)
            query_id, strand = query_strand.get(qname, (qname, "guide"))
            candidates.append(
                CandidateSite(
                    species=species,
                    assessed_strand=strand,
                    query_id=query_id,
                    transcript_id=transcript_id,
                    gene_id=gene_id,
                    gene_name=gene_name,
                    evidence="near_match",
                    site_class="near-match",
                    region="transcript",
                    region_start=geometry.ref_start,
                    region_end=geometry.ref_end,
                    mismatches=geometry.mismatches,
                    wobbles=geometry.wobbles,
                    bulges=geometry.bulges,
                )
            )
    return candidates


def near_match_search(
    config: Config,
    species: str,
    queries: Sequence[Query],
    transcript_fasta: Path,
    workdir: Path,
    *,
    index_prefix: str = "transcripts",
) -> list[CandidateSite]:
    """Full near-perfect-match search for every assessed strand of every query."""
    near = config.enumeration.near_match
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    runner = Bowtie2Runner(config=near.bowtie2, workdir=workdir)

    entries: list[tuple[str, str]] = []
    query_strand: dict[str, tuple[str, str]] = {}
    for query in queries:
        for strand in near.assess_strands:
            sequence = query.sequence_for(strand)
            name = f"{query.query_id}__{strand}"
            entries.append((name, sequence))
            query_strand[name] = (query.query_id, strand)
    if not entries:
        return []

    query_fasta = workdir / "queries.fa"
    write_query_fasta(query_fasta, entries)
    build_index(runner, transcript_fasta, index_prefix)
    sam_path = run_bowtie2(
        runner,
        index_prefix=index_prefix,
        query_fasta=query_fasta,
        sam_name="hits.sam",
        max_mismatches=near.max_mismatches,
        wobble_budget=near.wobble_budget,
        allow_bulges=near.allow_bulges,
        max_bulge_length=near.max_bulge_length,
    )
    return parse_sam_to_candidates(
        sam_path,
        species=species,
        query_strand=query_strand,
        max_mismatches=near.max_mismatches,
        max_bulges=near.max_bulges,
        max_bulge_length=near.max_bulge_length,
    )
