"""RefSeq reference ingest (Phase 3.5, §3.1).

RefSeq is a **dataset-scoped** reference: DeepRNAi's readouts are RefSeq accessions, and
mapping them onto our production GENCODE v50 reference was measured and rejected (only
81.5% of readouts would be scored against a byte-identical 3' UTR). GENCODE stays the
production reference; these tests cover the second route.

The thing worth testing hard is the CDS span, because every way of getting it wrong
produces a 3' UTR that is plausible and shifted.
"""

from __future__ import annotations

import gzip
from pathlib import Path

import pytest

from sirna_ot.config import load_config
from sirna_ot.refdata.extract import (
    HeaderParseError,
    iter_transcripts,
    parse_refseq_gbff,
    parse_refseq_header,
)
from sirna_ot.refdata.sources import file_by_role, resolve_files

# A cut-down gbff holding the shapes that actually occur in the real file.
GBFF = """\
LOCUS       NM_000014               4669 bp    mRNA    linear   PRI 22-MAR-2022
DEFINITION  Homo sapiens alpha-2-macroglobulin (A2M), transcript variant 1, mRNA.
ACCESSION   NM_000014
VERSION     NM_000014.6
FEATURES             Location/Qualifiers
     source          1..4669
                     /organism="Homo sapiens"
     gene            1..4669
                     /gene="A2M"
                     /db_xref="GeneID:2"
     CDS             71..4495
                     /gene="A2M"
                     /product="alpha-2-macroglobulin isoform a precursor"
                     /db_xref="GeneID:2"
ORIGIN
//
LOCUS       NR_999999                400 bp    ncRNA   linear   PRI 22-MAR-2022
DEFINITION  Homo sapiens test non-coding RNA (TESTNC), transcript variant 1, ncRNA.
VERSION     NR_999999.1
FEATURES             Location/Qualifiers
     gene            1..400
                     /gene="TESTNC"
                     /db_xref="GeneID:99"
ORIGIN
//
LOCUS       NM_000002                300 bp    mRNA    linear   PRI 22-MAR-2022
VERSION     NM_000002.1
FEATURES             Location/Qualifiers
     gene            1..300
                     /gene="PARTIAL1"
                     /db_xref="GeneID:3"
     CDS             <1..>290
                     /gene="PARTIAL1"
ORIGIN
//
LOCUS       NM_000003                300 bp    mRNA    linear   PRI 22-MAR-2022
VERSION     NM_000003.2
FEATURES             Location/Qualifiers
     gene            1..300
                     /gene="CDSTOEND"
                     /db_xref="GeneID:4"
     CDS             10..300
                     /gene="CDSTOEND"
ORIGIN
//
"""


@pytest.fixture
def gbff_path(tmp_path: Path) -> Path:
    path = tmp_path / "test_rna.gbff.gz"
    with gzip.open(path, "wt", encoding="utf-8", newline="\n") as handle:
        handle.write(GBFF)
    return path


def test_cds_spans_are_read_in_transcript_coordinates(gbff_path: Path):
    """The reason this file is preferred over the genomic GFF."""
    table = parse_refseq_gbff(gbff_path)
    entry = table["NM_000014.6"]
    assert (entry.start, entry.end) == (71, 4495)
    assert entry.length == 4669
    assert entry.gene_name == "A2M"
    assert entry.gene_id == "2"
    assert not entry.partial


def test_non_coding_records_have_no_cds_entry():
    """NR_/XR_ records have no CDS, so "3' UTR" is undefined rather than empty."""
    table = parse_refseq_gbff_text(GBFF)
    assert "NR_999999.1" not in table


def parse_refseq_gbff_text(text: str) -> dict:
    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "x.gbff"
        path.write_text(text, encoding="utf-8", newline="\n")
        return parse_refseq_gbff(path)


def test_partial_cds_is_flagged(gbff_path: Path):
    entry = parse_refseq_gbff(gbff_path)["NM_000002.1"]
    assert entry.partial
    assert (entry.start, entry.end) == (1, 290)


def test_accession_keys_carry_their_version(gbff_path: Path):
    """DeepRNAi's readouts are versioned; matching on a bare accession would be loose."""
    table = parse_refseq_gbff(gbff_path)
    assert "NM_000014.6" in table
    assert "NM_000014" not in table


def test_fasta_header_is_not_mined_for_a_gene_symbol():
    """The header carries only an accession and free text; guessing the rest is wrong."""
    record = parse_refseq_header(
        "NM_000014.6 Homo sapiens alpha-2-macroglobulin (A2M), transcript variant 1, mRNA"
    )
    assert record.transcript_id == "NM_000014.6"
    assert record.gene_name == ""
    assert record.gene_id == ""


def _fasta(tmp_path: Path, entries: list[tuple[str, str]]) -> Path:
    path = tmp_path / "rna.fna"
    path.write_text(
        "".join(f">{h}\n{s}\n" for h, s in entries), encoding="utf-8", newline="\n"
    )
    return path


def test_three_prime_utr_is_the_substring_after_the_cds(tmp_path: Path, gbff_path: Path):
    table = parse_refseq_gbff(gbff_path)
    sequence = "A" * 9 + "ATG" + "C" * 285 + "TGA"  # 300 nt, CDS 10..300
    fasta = _fasta(tmp_path, [("NM_000003.2 Homo sapiens test (CDSTOEND), mRNA", sequence)])
    records = {r.transcript_id: r for r, _ in iter_transcripts(fasta, "refseq", table)}
    record = records["NM_000003.2"]
    assert record.cds == (10, 300)
    assert record.utr5 == (1, 9)
    # The CDS runs to the final base, so there is no 3' UTR -- not a zero-length one.
    assert record.utr3 is None
    assert record.gene_name == "CDSTOEND"


def test_partial_cds_yields_no_three_prime_utr(tmp_path: Path, gbff_path: Path):
    """`71..>4495` means the record stops before the CDS does.

    Taking the bases after `end` would produce a short, confident, wrong UTR.
    """
    table = parse_refseq_gbff(gbff_path)
    fasta = _fasta(tmp_path, [("NM_000002.1 partial", "G" * 300)])
    record = next(r for r, _ in iter_transcripts(fasta, "refseq", table))
    assert record.utr3 is None


def test_length_disagreement_between_gbff_and_fasta_is_fatal(
    tmp_path: Path, gbff_path: Path
):
    """Both files describe one record. If they disagree, the span cannot be trusted."""
    table = parse_refseq_gbff(gbff_path)
    fasta = _fasta(tmp_path, [("NM_000003.2 wrong length", "G" * 250)])
    with pytest.raises(HeaderParseError, match="would silently mis-place"):
        list(iter_transcripts(fasta, "refseq", table))


def test_refseq_transcripts_require_a_cds_table(tmp_path: Path):
    fasta = _fasta(tmp_path, [("NM_000003.2 x", "ACGT")])
    with pytest.raises(ValueError, match="cds_table"):
        list(iter_transcripts(fasta, "refseq", None))


def test_noncoding_transcripts_survive_without_a_cds(tmp_path: Path, gbff_path: Path):
    """They keep their place in the gene map and the near-match route (§3.3)."""
    table = parse_refseq_gbff(gbff_path)
    fasta = _fasta(tmp_path, [("NR_999999.1 noncoding", "ACGT" * 100)])
    record = next(r for r, _ in iter_transcripts(fasta, "refseq", table))
    assert record.utr3 is None
    assert record.cds is None
    assert record.length == 400


# ---------------------------------------------------------------------------
# configuration and pinning
# ---------------------------------------------------------------------------


def test_refseq_species_is_pinned_by_accession_not_just_release():
    """The same annotation release is published under several assembly accessions."""
    config = load_config()
    _, ref = config.species("human_refseq")
    assert ref.source == "refseq"
    assert ref.release == "110"
    assert ref.refseq_accession == "GCF_000001405.40"
    assert ref.taxon_id == "9606"


def test_refseq_urls_are_fully_pinned():
    config = load_config()
    _, ref = config.species("human_refseq")
    files = {f.role: f for f in resolve_files(ref)}
    assert set(files) == {"transcripts", "rna_gbff"}
    for role, entry in files.items():
        assert "/9606/110/GCF_000001405.40_GRCh38.p14/" in entry.url, role
        assert "latest" not in entry.url.lower(), role
    assert file_by_role(ref, "rna_gbff").filename.endswith("_rna.gbff.gz")


def test_refseq_species_rejects_a_missing_accession():
    from pydantic import ValidationError

    from sirna_ot.config import SpeciesRef

    with pytest.raises(ValidationError):
        SpeciesRef(source="refseq", release="110", assembly="GRCh38.p14")


def test_production_reference_is_still_gencode():
    """RefSeq is dataset-scoped. The default species must not have moved."""
    config = load_config()
    key, ref = config.species()
    assert key == "human"
    assert ref.source == "gencode"
    assert ref.release == "50"
