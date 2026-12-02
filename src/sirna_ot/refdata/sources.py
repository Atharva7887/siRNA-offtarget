"""Reference source URL construction, parameterised by species (§3.1).

GENCODE publishes human and mouse only. Rat and cynomolgus — the tox-species comparison
the prompt asks for — come from Ensembl. Rather than retrofit that later, both sources
sit behind one ``resolve_files`` call from the start.

File roles
----------
``transcripts``
    Full transcript sequences. Used for the near-perfect-match search over whole
    transcripts (§3.3). Available for every species.
``pc_transcripts``
    GENCODE protein-coding transcripts, whose FASTA headers carry explicit
    ``UTR5:``/``CDS:``/``UTR3:`` spans. This is how we obtain 3' UTRs without parsing a
    GTF. GENCODE only.
``gtf``
    Annotation. Needed for 3' UTR extraction on Ensembl species, where the cDNA FASTA
    carries no UTR spans.
"""

from __future__ import annotations

from dataclasses import dataclass

from sirna_ot.config import SpeciesRef

GENCODE_BASE = "https://ftp.ebi.ac.uk/pub/databases/gencode"
ENSEMBL_BASE = "https://ftp.ensembl.org/pub"


@dataclass(frozen=True, slots=True)
class RefFile:
    role: str
    filename: str
    url: str
    #: True when this file is required for the core Phase-1 enumeration.
    required: bool = True


def _gencode_files(ref: SpeciesRef) -> list[RefFile]:
    release = ref.release
    lineage = ref.lineage
    # Human releases are bare integers ("50"); mouse releases carry an M prefix ("M38").
    # The directory and the file stem use the same token, so one value drives both.
    base = f"{GENCODE_BASE}/Gencode_{lineage}/release_{release}"
    stem = f"gencode.v{release}"
    return [
        RefFile(
            role="transcripts",
            filename=f"{stem}.transcripts.fa.gz",
            url=f"{base}/{stem}.transcripts.fa.gz",
        ),
        RefFile(
            role="pc_transcripts",
            filename=f"{stem}.pc_transcripts.fa.gz",
            url=f"{base}/{stem}.pc_transcripts.fa.gz",
        ),
    ]


def _ensembl_files(ref: SpeciesRef) -> list[RefFile]:
    species = (ref.ensembl_species or "").lower()
    binomial = species.capitalize()
    release = ref.release
    cdna_name = f"{binomial}.{ref.assembly}.cdna.all.fa.gz"
    gtf_name = f"{binomial}.{ref.assembly}.{release}.gtf.gz"
    return [
        RefFile(
            role="transcripts",
            filename=cdna_name,
            url=f"{ENSEMBL_BASE}/release-{release}/fasta/{species}/cdna/{cdna_name}",
        ),
        RefFile(
            role="gtf",
            filename=gtf_name,
            url=f"{ENSEMBL_BASE}/release-{release}/gtf/{species}/{gtf_name}",
            # 3' UTR extraction for Ensembl species needs this; the near-match search
            # does not. Marked optional so a transcript-only fetch stays cheap.
            required=False,
        ),
    ]


def resolve_files(ref: SpeciesRef) -> list[RefFile]:
    """Return the reference files for one configured species, in a stable order."""
    if ref.source == "gencode":
        files = _gencode_files(ref)
    elif ref.source == "ensembl":
        files = _ensembl_files(ref)
    else:  # pragma: no cover - pydantic restricts the literal
        raise ValueError(f"unsupported reference source {ref.source!r}")
    return sorted(files, key=lambda f: f.role)


def file_by_role(ref: SpeciesRef, role: str) -> RefFile:
    for candidate in resolve_files(ref):
        if candidate.role == role:
            return candidate
    available = ", ".join(f.role for f in resolve_files(ref))
    raise KeyError(
        f"source {ref.source!r} provides no file with role {role!r}; available: {available}"
    )
