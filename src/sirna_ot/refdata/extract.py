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


@dataclass(frozen=True, slots=True)
class RefSeqCds:
    """A CDS span read from a RefSeq GenBank flat file, in transcript coordinates."""

    accession: str
    length: int
    start: int
    end: int
    gene_name: str
    gene_id: str
    #: True when the annotation marks the CDS as running off the end of the record
    #: (`<1..600`, `71..>4495`). A 3' UTR is then not well defined -- the record simply
    #: stops before the coding sequence does -- so these are excluded from the UTR
    #: FASTA and counted, rather than yielding a short, wrong UTR.
    partial: bool = False
    #: True when the CDS location was a join()/complement() rather than a simple span.
    compound: bool = False


_CDS_LOCATION_RE = re.compile(r"[<>]?(\d+)\.\.[<>]?(\d+)")


def _parse_cds_location(location: str) -> tuple[int, int, bool, bool] | None:
    """Return (start, end, partial, compound) from a GenBank location string."""
    text = location.strip()
    if not text:
        return None
    partial = "<" in text or ">" in text
    compound = text.startswith(("join(", "complement(", "order("))
    spans = _CDS_LOCATION_RE.findall(text)
    if not spans:
        return None
    starts = [int(a) for a, _ in spans]
    ends = [int(b) for _, b in spans]
    return min(starts), max(ends), partial, compound


def parse_refseq_gbff(path: Path) -> dict[str, RefSeqCds]:
    """Stream a RefSeq ``*_rna.gbff.gz`` and return CDS spans by ``accession.version``.

    Streamed line by line rather than parsed with Bio.SeqIO: the file is ~470 MB
    compressed and we need five fields per record, so building full SeqRecords (with
    sequences, references and every qualifier) would cost minutes and gigabytes for
    nothing.

    The CDS location is taken in **transcript** coordinates, which is the whole reason
    this file is preferred over the genomic GFF -- no exon arithmetic, so nothing to get
    subtly wrong on the records that carry indels relative to the genome.
    """
    table: dict[str, RefSeqCds] = {}
    accession = ""
    length = 0
    gene_name = ""
    gene_id = ""
    cds_location = ""
    in_cds_location = False

    def flush() -> None:
        nonlocal accession, length, gene_name, gene_id, cds_location, in_cds_location
        if accession and cds_location:
            parsed = _parse_cds_location(cds_location)
            if parsed is not None:
                start, end, partial, compound = parsed
                table[accession] = RefSeqCds(
                    accession=accession,
                    length=length,
                    start=start,
                    end=end,
                    gene_name=gene_name,
                    gene_id=gene_id,
                    partial=partial,
                    compound=compound,
                )
        accession, length, gene_name, gene_id = "", 0, "", ""
        cds_location, in_cds_location = "", False

    with open_maybe_gzip(path) as handle:
        for line in handle:
            if line.startswith("//"):
                flush()
                continue
            if line.startswith("LOCUS"):
                parts = line.split()
                # LOCUS  NM_000014  4669 bp  mRNA  linear  PRI  22-MAR-2022
                if len(parts) >= 3 and parts[2].isdigit():
                    length = int(parts[2])
                continue
            if line.startswith("VERSION"):
                parts = line.split()
                if len(parts) >= 2:
                    accession = parts[1]
                continue
            # Feature keys sit at column 5; qualifiers at column 21.
            if line.startswith("     ") and not line.startswith("      "):
                in_cds_location = False
                key = line[5:21].strip()
                if key == "CDS" and not cds_location:
                    cds_location = line[21:].strip()
                    in_cds_location = True
                continue
            if line.startswith(" " * 21):
                body = line[21:]
                if in_cds_location and not body.lstrip().startswith("/"):
                    # A location long enough to wrap continues on the next line.
                    cds_location += body.strip()
                    continue
                in_cds_location = False
                stripped = body.strip()
                if not gene_name and stripped.startswith('/gene="'):
                    gene_name = stripped[len('/gene="') : -1]
                elif not gene_id and stripped.startswith('/db_xref="GeneID:'):
                    gene_id = stripped[len('/db_xref="GeneID:') : -1]
    flush()
    return table


def parse_refseq_header(header: str) -> TranscriptRecord:
    """Parse a RefSeq transcript FASTA header.

    Example::

        NM_000014.6 Homo sapiens alpha-2-macroglobulin (A2M), transcript variant 1, mRNA

    It carries an accession and a free-text description and **nothing else** -- no gene
    id, no UTR spans. Gene identity and CDS boundaries come from the GenBank flat file
    instead; parsing the parenthesised symbol out of the description would be guessing.
    """
    parts = header.strip().split(None, 1)
    if not parts:
        raise HeaderParseError("empty FASTA header")
    return TranscriptRecord(
        transcript_id=parts[0], gene_id="", gene_name="", length=0
    )


def iter_transcripts(
    path: Path,
    source: str,
    cds_table: dict[str, RefSeqCds] | None = None,
) -> Iterator[tuple[TranscriptRecord, str]]:
    """Stream (record, sequence) pairs from a transcript FASTA.

    `cds_table` is required for RefSeq and ignored otherwise: RefSeq keeps its UTR spans
    in a separate file, so the join happens here rather than in the header parser.
    """
    if source == "gencode":
        parse = parse_gencode_header
    elif source == "refseq":
        parse = parse_refseq_header
        if cds_table is None:
            raise ValueError(
                "RefSeq transcripts need a cds_table from parse_refseq_gbff(): the "
                "FASTA header carries no UTR spans, and inferring them would be a guess"
            )
    else:
        parse = parse_ensembl_header

    with open_maybe_gzip(path) as handle:
        for header, sequence in SimpleFastaParser(handle):
            record = parse(header)
            if source == "refseq":
                record = _apply_refseq_cds(record, sequence, cds_table or {})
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


def _apply_refseq_cds(
    record: TranscriptRecord, sequence: str, cds_table: dict[str, RefSeqCds]
) -> TranscriptRecord:
    """Attach UTR/CDS spans from the gbff table, refusing to guess when they disagree."""
    entry = cds_table.get(record.transcript_id)
    length = len(sequence)
    if entry is None:
        # Non-coding (NR_/XR_) records have no CDS and legitimately no 3' UTR. They stay
        # in the gene map and in the full-transcript near-match route (§3.3).
        return TranscriptRecord(
            transcript_id=record.transcript_id,
            gene_id="",
            gene_name="",
            length=length,
        )
    if entry.length and entry.length != length:
        # The flat file and the FASTA describe the same record; if they disagree on its
        # length, the CDS span cannot be trusted against this sequence.
        raise HeaderParseError(
            f"{record.transcript_id}: gbff length {entry.length} != FASTA length "
            f"{length}. Applying the CDS span anyway would silently mis-place the UTR."
        )
    utr5 = (1, entry.start - 1) if entry.start > 1 else None
    utr3 = (entry.end + 1, length) if (entry.end < length and not entry.partial) else None
    return TranscriptRecord(
        transcript_id=record.transcript_id,
        gene_id=entry.gene_id,
        gene_name=entry.gene_name,
        length=length,
        utr5=utr5,
        cds=(entry.start, entry.end),
        utr3=utr3,
    )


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
    if ref.source == "ensembl":
        raise NotImplementedError(
            f"3' UTR extraction for species {key!r} (source {ref.source!r}) requires GTF "
            "parsing, which is not implemented yet. Ensembl cDNA FASTA carries no UTR "
            "spans. Full-transcript near-match search (§3.3) does work for this species; "
            "only the seed-site route (§3.2) is blocked."
        )
    if ref.source not in {"gencode", "refseq"}:  # pragma: no cover - pydantic guards
        raise NotImplementedError(f"unsupported reference source {ref.source!r}")

    cds_table: dict[str, RefSeqCds] | None = None
    if ref.source == "refseq":
        # RefSeq keeps its UTR spans in a separate file; see `_refseq_files`.
        cds_table = parse_refseq_gbff(local_path(config, key, "rna_gbff"))
        source_path = local_path(config, key, "transcripts")
    else:
        source_path = local_path(config, key, "pc_transcripts")
    out_dir = species_cache_dir(Path(config.paths.cache_dir), key, ref) / "derived"

    utr_records: list[tuple[str, str]] = []
    gene_rows: list[tuple[str, str, str, int]] = []
    skipped_no_utr3 = 0
    length_mismatches: list[str] = []

    def _records() -> Iterator[tuple[TranscriptRecord, str]]:
        """Yield records, surviving a per-record length disagreement.

        `_apply_refseq_cds` refuses to place a CDS span on a sequence of a different
        length, because the resulting UTR would be confidently shifted. A handful of
        such records in a whole transcriptome is an upstream oddity worth recording;
        a large share of them means the FASTA and the flat file are from different
        releases, which is checked after the pass.
        """
        iterator = iter_transcripts(source_path, ref.source, cds_table)
        while True:
            try:
                yield next(iterator)
            except StopIteration:
                return
            except HeaderParseError as error:
                length_mismatches.append(str(error).split(":")[0])

    for record, sequence in _records():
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

    seen = len(gene_rows) + len(length_mismatches)
    if length_mismatches and seen and len(length_mismatches) / seen > 0.01:
        raise HeaderParseError(
            f"{len(length_mismatches)} of {seen} transcripts ({len(length_mismatches)/seen:.1%}) "
            "disagree on length between the sequence file and the annotation file. That "
            "is not an upstream oddity, it means the two files are from different "
            "releases. Check the pins before trusting any UTR derived from them."
        )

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
                "length_mismatches": len(length_mismatches),
                "length_mismatch_ids": sorted(length_mismatches)[:50],
                "min_length": min_length,
            }
        ),
    )
    return {"three_prime_utr_fasta": fasta_path, "gene_map": map_path, "stats": stats_path}
