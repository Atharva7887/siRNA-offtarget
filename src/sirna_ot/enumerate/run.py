"""Orchestration for Level 1 enumeration.

Ties the two evidence routes together and stamps the result with everything needed to
reproduce it (§1.4):

  * seed route      — canonical seed-complement sites in 3' UTRs (``seed.py``)
  * near-match route — full-guide alignment over whole transcripts (``align.py``)

``seed.py`` and ``align.py`` stay free of I/O and config so they remain directly unit
testable; this module is where files, config and provenance meet.
"""

from __future__ import annotations

import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator, Sequence

from Bio.SeqIO.FastaIO import SimpleFastaParser

from sirna_ot.canonical import canonical_json, write_text_atomic
from sirna_ot.config import Config
from sirna_ot.enumerate.align import near_match_search
from sirna_ot.enumerate.seed import classify_seed_sites
from sirna_ot.enumerate.sites import CandidateSite, Query, write_candidate_table
from sirna_ot.refdata.fetch import open_maybe_gzip
from sirna_ot.refdata.manifest import Manifest


def _parse_utr_header(header: str) -> tuple[str, str, str]:
    """Headers written by ``refdata.extract``: id|gene_id|gene_name|3utr|start-end."""
    fields = header.split("|")
    transcript_id = fields[0] if fields else header
    gene_id = fields[1] if len(fields) > 1 else ""
    gene_name = fields[2] if len(fields) > 2 else ""
    return transcript_id, gene_id, gene_name


def iter_fasta(path: Path) -> Iterator[tuple[str, str]]:
    with open_maybe_gzip(Path(path)) as handle:
        for header, sequence in SimpleFastaParser(handle):
            yield header.split()[0], sequence.upper()


def seed_site_search(
    config: Config,
    species: str,
    queries: Sequence[Query],
    utr_fasta: Path,
) -> list[CandidateSite]:
    """Enumerate canonical seed sites for every assessed strand in every 3' UTR."""
    seed_cfg = config.enumeration.seed
    classes = tuple(config.enumeration.site_classes)
    strands = config.enumeration.near_match.assess_strands

    candidates: list[CandidateSite] = []
    for header, sequence in iter_fasta(utr_fasta):
        transcript_id, gene_id, gene_name = _parse_utr_header(header)
        for query in queries:
            for strand in strands:
                guide = query.sequence_for(strand)
                for site in classify_seed_sites(
                    guide,
                    sequence,
                    seed_start=seed_cfg.start,
                    seed_end=seed_cfg.end,
                    include_classes=classes,
                ):
                    candidates.append(
                        CandidateSite(
                            species=species,
                            assessed_strand=strand,
                            query_id=query.query_id,
                            transcript_id=transcript_id,
                            gene_id=gene_id,
                            gene_name=gene_name,
                            evidence="seed",
                            site_class=site.site_class,
                            region="3utr",
                            region_start=site.start,
                            region_end=site.end,
                        )
                    )
    return candidates


def _git_commit(repo_root: Path) -> str:
    """Pipeline commit for the provenance block. Never raises."""
    try:
        completed = subprocess.run(
            ["git", "-C", str(repo_root), "rev-parse", "HEAD"],
            capture_output=True,
            text=True,
            timeout=10,
        )
    except (OSError, subprocess.SubprocessError):
        return "unknown"
    if completed.returncode != 0:
        return "unknown"
    return completed.stdout.strip() or "unknown"


def _is_dirty(repo_root: Path) -> bool:
    try:
        completed = subprocess.run(
            ["git", "-C", str(repo_root), "status", "--porcelain"],
            capture_output=True,
            text=True,
            timeout=10,
        )
    except (OSError, subprocess.SubprocessError):
        return True
    return bool(completed.stdout.strip())


@dataclass(frozen=True, slots=True)
class EnumerationResult:
    candidates: tuple[CandidateSite, ...]
    table_path: Path
    table_sha256: str
    provenance_path: Path
    provenance: dict


def enumerate_candidates(
    config: Config,
    queries: Sequence[Query],
    *,
    species: str | None = None,
    utr_fasta: Path | None = None,
    transcript_fasta: Path | None = None,
    workdir: Path | None = None,
    output_dir: Path | None = None,
    manifest: Manifest | None = None,
    repo_root: Path | None = None,
) -> EnumerationResult:
    """Run both routes and write the candidate table plus a provenance record.

    Either route may be skipped by passing ``None`` for its reference file, which is
    what makes the seed route usable for Ensembl species whose 3' UTRs we cannot yet
    extract. Which routes ran is recorded in the provenance block, so a partial run can
    never be mistaken for a complete one.
    """
    species_key, species_ref = config.species(species)
    output_dir = Path(output_dir or config.paths.reports_dir)
    repo_root = Path(repo_root or Path(__file__).resolve().parents[3])

    candidates: list[CandidateSite] = []
    routes: list[str] = []

    if utr_fasta is not None:
        candidates.extend(seed_site_search(config, species_key, queries, Path(utr_fasta)))
        routes.append("seed")

    if transcript_fasta is not None:
        candidates.extend(
            near_match_search(
                config,
                species_key,
                queries,
                Path(transcript_fasta),
                Path(workdir or (config.paths.data_dir / "work" / species_key)),
            )
        )
        routes.append("near_match")

    if not routes:
        raise ValueError(
            "no enumeration route was enabled: pass utr_fasta, transcript_fasta, or both"
        )

    columns = config.output.candidate_table_columns
    table_path = output_dir / f"candidates_{species_key}.tsv"
    table_sha = write_candidate_table(
        table_path, candidates, columns, config.determinism.float_format
    )

    provenance = {
        "pipeline_version": __import__("sirna_ot").__version__,
        "pipeline_commit": _git_commit(repo_root),
        "working_tree_dirty": _is_dirty(repo_root),
        "config_mode": config.mode,
        "species": species_key,
        "reference": {
            "source": species_ref.source,
            "release": species_ref.release,
            "assembly": species_ref.assembly,
            "manifest_content_hash": manifest.content_hash if manifest else None,
        },
        "routes": sorted(routes),
        "parameters": {
            "seed": config.enumeration.seed.model_dump(),
            "site_classes": list(config.enumeration.site_classes),
            "near_match": config.enumeration.near_match.model_dump(),
        },
        "determinism": config.determinism.model_dump(),
        "queries": [
            {
                "query_id": q.query_id,
                "guide": q.guide,
                "passenger": q.passenger_sequence,
                "passenger_is_derived": q.passenger_is_derived,
            }
            for q in sorted(queries, key=lambda q: q.query_id)
        ],
        "result": {
            "n_candidates": len(candidates),
            "candidate_table": table_path.name,
            "candidate_table_sha256": table_sha,
        },
    }
    provenance_path = output_dir / f"provenance_{species_key}.json"
    write_text_atomic(provenance_path, canonical_json(provenance))

    from sirna_ot.enumerate.sites import sort_candidates

    return EnumerationResult(
        candidates=tuple(sort_candidates(candidates)),
        table_path=table_path,
        table_sha256=table_sha,
        provenance_path=provenance_path,
        provenance=provenance,
    )
