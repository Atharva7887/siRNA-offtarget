"""Nucleotide primitives shared by the enumerator and (later) the feature modules.

Named ``nucleic`` rather than ``sequence`` to avoid confusion with the Phase-4 feature
module ``features/sequence.py``, which computes model features rather than primitives.

Convention used throughout the pipeline: sequences are held internally in the **DNA
alphabet** (T, not U), because every reference FASTA we consume is DNA. RNA input is
normalised on entry. Where the distinction is biologically meaningful — G:U wobble
pairing — it is handled explicitly in the alignment code, not by the alphabet.
"""

from __future__ import annotations

DNA_ALPHABET = frozenset("ACGT")
_COMPLEMENT = str.maketrans("ACGTUNacgtun", "TGCAANtgcaan")

# Pairs that are legal in an RNA duplex but are *not* Watson-Crick. Keys are
# (guide_base, target_base) in the DNA alphabet, where T stands for U.
WOBBLE_PAIRS = {
    ("G", "T"): "G:U",  # guide G opposite target U
    ("T", "G"): "U:G",  # guide U opposite target G
}


class SequenceError(ValueError):
    """Raised when a sequence cannot be interpreted unambiguously."""


def normalise(seq: str, *, name: str = "sequence", allow_n: bool = True) -> str:
    """Upper-case, strip whitespace, and convert RNA U to DNA T.

    Fails loudly on unexpected characters rather than silently dropping them: a guide
    sequence with a stray character is a data problem, not something to paper over.
    """
    if seq is None:
        raise SequenceError(f"{name} is None")
    cleaned = "".join(seq.split()).upper().replace("U", "T")
    if not cleaned:
        raise SequenceError(f"{name} is empty")
    allowed = DNA_ALPHABET | ({"N"} if allow_n else set())
    bad = sorted(set(cleaned) - allowed)
    if bad:
        raise SequenceError(
            f"{name} contains unsupported characters {bad}; "
            f"expected only {sorted(allowed)} (RNA U is accepted and converted to T)"
        )
    return cleaned


def complement(seq: str) -> str:
    return seq.translate(_COMPLEMENT)


def reverse_complement(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def is_watson_crick(guide_base: str, target_base: str) -> bool:
    """True if the two bases form a canonical pair in a guide:target duplex."""
    return complement(guide_base) == target_base


def classify_pair(guide_base: str, target_base: str) -> str:
    """Classify one column of a guide:target duplex.

    Returns ``"WC"`` for a Watson-Crick pair, ``"G:U"`` / ``"U:G"`` for a wobble (named
    by which strand carries the G), or ``"mismatch"``.

    Wobbles are kept distinct from mismatches throughout: §3.3 requires them recorded
    separately and by strand, because a plain mismatch count discards exactly the
    structure that distinguishes real off-targets.
    """
    if is_watson_crick(guide_base, target_base):
        return "WC"
    return WOBBLE_PAIRS.get((guide_base, target_base), "mismatch")
