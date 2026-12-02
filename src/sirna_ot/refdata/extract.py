"""Extract and cache transcript sequences, 3' UTRs and gene<->transcript mapping (§3.1).

3' UTR provenance differs by source, and the difference is load-bearing:

GENCODE
    ``*.pc_transcripts.fa.gz`` headers carry explicit ``UTR5:``/``CDS:``/``UTR3:``
    transcript-relative spans, so the 3' UTR is a substring operation with no
    coordinate arithmetic and no genome FASTA. This is the authoritative route.

Ensembl (rat, cynomolgus)
    The cDNA FASTA carries no UTR spans; the GTF is required. Implemented as an
    explicit ``NotImplementedError`` rather than a silent empty result — see
    ``extract_three_prime_utrs``.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator

from Bio.SeqIO.FastaIO import SimpleFastaParser

from sirna_ot.canonical import write_text_atomic, write_tsv_atomic
from sirna_ot.config import Config
from sirna_ot.refdata.fetch import local_path, open_maybe_gzip, species_cache_dir

_SPAN_RE = re.compile(r"^(UTR5|CDS|UTR3):(\d+)-(\d+)$")

GENE_MAP_COLUMNS = ("transcript_id", "gene_id", "gene_name", "transcript_length")


@dataclass(frozen=True, slots=True)
class TranscriptRecord:
    transcript_id: str
    gene_id: str
    gene_name: str
    length: int
    utr5: tuple[int, int] | None = None
    cds: tuple[int, int] | None = None
    utr3: tuple[int, int] | None = None


class HeaderParseError(ValueError):
    pass


def parse_gencode_header(header: str) -> TranscriptRecord:
    """Parse a GENCODE FASTA header.

    Example::

        ENST00000641515.2|ENSG00000186092.7|OTTHUMG...|OTTHUMT...|OR4F5-201|OR4F5|2618|
        UTR5:1-60|CDS:61-1041|UTR3:1042-2618|
    """
    fields = [f for f in header.strip().split("|") if f != ""]
    if len(fields) < 6:
        raise HeaderParseError(f"not a GENCODE header: {header[:120]!r}")

    transcript_id, gene_id = fields[0], fields[1]
    gene_name = fields[5]

    length = 0
    for field in fields[6:]:
        if field.isdigit():
            length = int(field)
            break

    spans: dict[str, tuple[int, int]] = {}
    for field in fields[6:]:
        match = _SPAN_RE.match(field)
        if match:
            kind, start, end = match.group(1), int(match.group(2)), int(match.group(3))
            # GENCODE occasionally lists a region in two parts; keep the outer bounds.
            if kind in spans:
                spans[kind] = (min(spans[kind][0], start), max(spans[kind][1], end))
            else:
                spans[kind] = (start, end)

    return TranscriptRecord(
        transcript_id=transcript_id,
        gene_id=gene_id,
        gene_name=gene_name,
        length=length,
        utr5=spans.get("UTR5"),
        cds=spans.get("CDS"),
        utr3=spans.get("UTR3"),
    )


def parse_ensembl_header(header: str) -> TranscriptRecord:
    """Parse an Ensembl cDNA FASTA header (no UTR spans are available there)."""
    parts = header.strip().split()
    if not parts:
        raise HeaderParseError("empty FASTA header")
    transcript_id = parts[0]
    attributes = {}
    for token in parts[1:]:
        if ":" in token:
            key, _, value = token.partition(":")
            attributes.setdefault(key, value)
    return TranscriptRecord(
        transcript_id=transcript_id,
        gene_id=attributes.get("gene", ""),
        gene_name=attributes.get("gene_symbol", ""),
        length=0,
    )


def iter_transcripts(path: Path, source: str) -> Iterator[tuple[TranscriptRecord, str]]:
    """Stream (record, sequence) pairs from a transcript FASTA."""
    parse = parse_gencode_header if source == "gencode" else parse_ensembl_header
    with open_maybe_gzip(path) as handle:
        for header, sequence in SimpleFastaParser(handle):
            record = parse(header)
            if record.length == 0:
                record = TranscriptRecord(
                    transcript_id=record.transcript_id,
                    gene_id=record.gene_id,
                    gene_name=record.gene_name,
                    length=len(sequence),
                    utr5=record.utr5,
                    cds=record.cds,
                    utr3=record.utr3,
                )
            yield record, sequence.upper()


def _wrap(sequence: str, width: int = 60) -> str:
    return "\n".join(sequence[i : i + width] for i in range(0, len(sequence), width))


def extract_three_prime_utrs(
    config: Config,
    species: str | None = None,
    *,
    min_length: int = 1,
) -> dict[str, Path]:
    """Write a cached 3' UTR FASTA and a gene<->transcript map.

    Returns a mapping of artefact name -> path. Output is deterministic: records are
    sorted by transcript id and written with LF endings and a fixed wrap width.
    """
    key, ref = config.species(species)
    if ref.source != "gencode":
        raise NotImplementedError(
            f"3' UTR extraction for species {key!r} (source {ref.source!r}) requires GTF "
            "parsing, which is not implemented yet. Ensembl cDNA FASTA carries no UTR "
            "spans. Full-transcript near-match search (§3.3) does work for this species; "
            "only the seed-site route (§3.2) is blocked."
        )

    source_path = local_path(config, key, "pc_transcripts")
    out_dir = species_cache_dir(Path(config.paths.cache_dir), key, ref) / "derived"

    utr_records: list[tuple[str, str]] = []
    gene_rows: list[tuple[str, str, str, int]] = []
    skipped_no_utr3 = 0

    for record, sequence in iter_transcripts(source_path, ref.source):
        gene_rows.append(
            (record.transcript_id, record.gene_id, record.gene_name, record.length)
        )
        if record.utr3 is None:
            skipped_no_utr3 += 1
            continue
        start, end = record.utr3
        utr = sequence[start - 1 : end]
        if len(utr) < min_length:
            continue
        header = f"{record.transcript_id}|{record.gene_id}|{record.gene_name}|3utr|{start}-{end}"
        utr_records.append((header, utr))

    utr_records.sort(key=lambda item: item[0])
    gene_rows.sort(key=lambda row: row[0])

    fasta_text = "".join(f">{h}\n{_wrap(s)}\n" for h, s in utr_records)
    fasta_path = out_dir / "three_prime_utr.fa"
    map_path = out_dir / "gene_transcript_map.tsv"
    stats_path = out_dir / "extract_stats.json"

    write_text_atomic(fasta_path, fasta_text)
    write_tsv_atomic(map_path, gene_rows, GENE_MAP_COLUMNS)

    from sirna_ot.canonical import canonical_json

    write_text_atomic(
        stats_path,
        canonical_json(
            {
                "species": key,
                "source": ref.source,
                "release": ref.release,
                "assembly": ref.assembly,
                "transcripts_seen": len(gene_rows),
                "three_prime_utrs_written": len(utr_records),
                "transcripts_without_utr3": skipped_no_utr3,
                "min_length": min_length,
            }
        ),
    )
    return {"three_prime_utr_fasta": fasta_path, "gene_map": map_path, "stats": stats_path}
