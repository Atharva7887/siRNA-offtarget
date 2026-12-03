"""Sequence features (§6.1): positional one-hot, k-mer composition, GC, seed identity,
end asymmetry.

Guide length is not constant in real data -- DeepRNAi carries 22-mers and 23-mers, not
the textbook 21 -- so positional encoding has to decide what to do about that, and the
decision is visible rather than implicit:

* Positions are counted from the **5' end of the guide**, because that is where the seed
  is and where RISC loading asymmetry is determined. Counting from the 3' end would put
  the seed at a different column for a 22-mer than for a 23-mer, and the model would
  never see a consistent seed position.
* A guide shorter than `n_positions` leaves its tail columns at zero **and sets
  `guide_truncated`/`guide_length`**, so "this base is absent" is distinguishable from
  "this base is not A".
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field
from itertools import product
from typing import Any

from sirna_ot.baselines.base import Instance
from sirna_ot.features.base import FeatureError
from sirna_ot.nucleic import normalise

BASES = ("A", "C", "G", "T")


def _kmers(k: int) -> tuple[str, ...]:
    return tuple("".join(p) for p in product(BASES, repeat=k))


@dataclass(frozen=True)
class SequenceFeatures:
    """Composition and positional identity of the guide strand."""

    name: str = "sequence"
    #: How many 5'->3' positions get a one-hot block. 21 covers the canonical siRNA
    #: guide; longer guides keep their extra 3' bases out of the positional block and
    #: inside the composition features, which is where a 3'-overhang base belongs.
    n_positions: int = 21
    #: k-mer composition orders. 1 and 2 give 4 + 16 = 20 columns; 3 would add 64 and is
    #: off by default because at a few hundred compounds it is mostly variance.
    kmer_orders: tuple[int, ...] = (1, 2)
    seed_start: int = 2
    seed_end: int = 8
    #: How many terminal bases define each end for the asymmetry features.
    end_window: int = 4

    def __post_init__(self) -> None:
        if self.n_positions < 1:
            raise FeatureError("n_positions must be at least 1")
        if any(k < 1 for k in self.kmer_orders):
            raise FeatureError("k-mer orders must be >= 1")
        if self.seed_start < 1 or self.seed_end < self.seed_start:
            raise FeatureError("seed window must satisfy 1 <= start <= end")
        if self.end_window < 1:
            raise FeatureError("end_window must be at least 1")

    @property
    def columns(self) -> tuple[str, ...]:
        cols: list[str] = []
        for position in range(1, self.n_positions + 1):
            cols.extend(f"seq_pos{position:02d}_{base}" for base in BASES)
        for k in self.kmer_orders:
            cols.extend(f"seq_kmer{k}_{kmer}" for kmer in _kmers(k))
        cols.extend(
            [
                "seq_gc_fraction",
                "seq_seed_gc_fraction",
                "seq_seed_au_count",
                "seq_end_au_asymmetry",
                "seq_five_prime_au_fraction",
                "seq_three_prime_au_fraction",
                "seq_guide_length",
                "seq_guide_truncated",
            ]
        )
        return tuple(cols)

    def compute(self, instance: Instance) -> dict[str, float]:
        guide = normalise(instance.guide, name="guide")
        values: dict[str, float] = {}

        # -- positional one-hot ------------------------------------------------
        for position in range(1, self.n_positions + 1):
            base_here = guide[position - 1] if position <= len(guide) else None
            for base in BASES:
                values[f"seq_pos{position:02d}_{base}"] = float(base_here == base)

        # -- k-mer composition --------------------------------------------------
        for k in self.kmer_orders:
            windows = [guide[i : i + k] for i in range(len(guide) - k + 1)]
            total = len(windows)
            counts: dict[str, int] = {}
            for window in windows:
                counts[window] = counts.get(window, 0) + 1
            for kmer in _kmers(k):
                values[f"seq_kmer{k}_{kmer}"] = (
                    counts.get(kmer, 0) / total if total else 0.0
                )

        # -- composition summaries ---------------------------------------------
        values["seq_gc_fraction"] = _gc(guide)

        if len(guide) >= self.seed_end:
            seed = guide[self.seed_start - 1 : self.seed_end]
        else:
            # Too short for the configured window. Encode what exists rather than
            # inventing bases; `seq_guide_truncated` already flags the instance.
            seed = guide[self.seed_start - 1 :]
        values["seq_seed_gc_fraction"] = _gc(seed)
        values["seq_seed_au_count"] = float(sum(1 for b in seed if b in "AT"))

        window = min(self.end_window, len(guide))
        five_au = _au(guide[:window])
        three_au = _au(guide[-window:]) if window else 0.0
        values["seq_five_prime_au_fraction"] = five_au
        values["seq_three_prime_au_fraction"] = three_au
        # Positive means the 5' end of the guide is the AU-richer (less stable) one,
        # which is the thermodynamic asymmetry that favours loading this strand into
        # RISC. Kept as a signed difference so the direction survives.
        values["seq_end_au_asymmetry"] = five_au - three_au

        values["seq_guide_length"] = float(len(guide))
        values["seq_guide_truncated"] = float(len(guide) < self.n_positions)
        return values

    def describe(self) -> dict[str, Any]:
        return {
            "family": self.name,
            "n_positions": self.n_positions,
            "kmer_orders": list(self.kmer_orders),
            "seed_window": [self.seed_start, self.seed_end],
            "end_window": self.end_window,
            "positional_origin": "5' end of the guide",
        }


def _gc(sequence: str) -> float:
    if not sequence:
        return 0.0
    return sum(1 for base in sequence if base in "GC") / len(sequence)


def _au(sequence: str) -> float:
    if not sequence:
        return 0.0
    return sum(1 for base in sequence if base in "AT") / len(sequence)
