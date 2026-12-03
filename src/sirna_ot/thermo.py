"""Nearest-neighbour RNA duplex thermodynamics.

Underpins the siDirect seed-Tm baseline (§4.1) and the Phase-4 thermodynamic features.
Kept at package root rather than under ``features/`` because the Phase-2 baseline needs
it before ``features/`` exists; ``features/thermo.py`` will wrap this rather than
duplicate it.

Parameter set
-------------
Xia et al. (1998) / Turner 2004 for RNA-RNA Watson-Crick duplexes in 1 M NaCl.

The published siDirect rule (Naito et al. 2009) used **Freier et al. 1986** instead.
That matters more than it looks: the two parameter sets put Tm on *different scales*,
so **the published 21.5 degC threshold is not transferable to these parameters**. It
must be re-derived. §4.1 asks for exactly that, and `SeedTmRule` refuses to pretend
otherwise -- see `baselines/sidirect.py`.

Validation
----------
These parameters reproduce the siSPOTR SPS table (16,384 seven-mers) to **0.00
kcal/mol** at the table's 2 dp. Two hand-checks that follow from the numbers alone:

    AAAAAAA: 4.09 + 6*(-0.93) + 2*0.45 = -0.59   (the least stable 7-mer)
    GGGGGGC: 4.09 + 5*(-3.26) + (-3.42) + 0 = -15.63  (the most stable)

Both match the published table exactly. See ``tests/test_thermo.py``.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from sirna_ot.nucleic import normalise, reverse_complement

#: Gas constant, cal/(mol K).
R_CAL = 1.9872

#: Reference temperature for dG37, kelvin.
T37_K = 310.15

#: Helix initiation. (dH kcal/mol, dS cal/(mol K), dG37 kcal/mol)
INIT = (3.61, -1.5, 4.09)

#: Penalty applied once per helix end closed by an A-U pair.
TERMINAL_AU = (3.72, 10.5, 0.45)

# Nearest-neighbour stacks, keyed by the 5'->3' dinucleotide of either strand.
# Only ten are independent: a stack and its reverse complement are the same physical
# stack (5'XY3'/3'X'Y'5' read from the other side is 5'Y'X'3'/3'YX5'). All sixteen are
# written out explicitly rather than canonicalised at runtime, because a silent error
# in a symmetry helper would be invisible in the output.
# Values: (dH kcal/mol, dS cal/(mol K), dG37 kcal/mol). T stands for U.
NN_PARAMS: dict[str, tuple[float, float, float]] = {
    "AA": (-6.82, -19.0, -0.93),
    "TT": (-6.82, -19.0, -0.93),   # revcomp of AA
    "AT": (-9.38, -26.7, -1.10),
    "TA": (-7.69, -20.5, -1.33),
    "CA": (-10.44, -26.9, -2.11),
    "TG": (-10.44, -26.9, -2.11),  # revcomp of CA
    "CT": (-10.48, -27.1, -2.08),
    "AG": (-10.48, -27.1, -2.08),  # revcomp of CT
    "GA": (-12.44, -32.5, -2.35),
    "TC": (-12.44, -32.5, -2.35),  # revcomp of GA
    "GT": (-11.40, -29.5, -2.24),
    "AC": (-11.40, -29.5, -2.24),  # revcomp of GT
    "CG": (-10.64, -26.7, -2.36),
    "GG": (-13.39, -32.7, -3.26),
    "CC": (-13.39, -32.7, -3.26),  # revcomp of GG
    "GC": (-14.88, -36.9, -3.42),
}

#: Bases that make a terminal pair an A-U pair.
_AU_BASES = frozenset("AT")


class ThermoError(ValueError):
    pass


@dataclass(frozen=True, slots=True)
class DuplexThermo:
    """Thermodynamics of one perfectly paired RNA duplex."""

    sequence: str
    dH: float  # kcal/mol
    dS: float  # cal/(mol K)
    dG37: float  # kcal/mol

    def melting_temperature(self, strand_concentration: float) -> float:
        """Tm in degrees Celsius for a non-self-complementary duplex.

        ``strand_concentration`` is total strand concentration C_T in mol/L. The term
        is ``R ln(C_T / 4)``; for a self-complementary duplex it would be ``C_T``, not
        ``C_T / 4``, and we do not special-case that because seed duplexes are not
        self-complementary in general.

        Tm depends on concentration, so any threshold expressed in degrees Celsius is
        only meaningful alongside the concentration it was derived at.
        """
        if strand_concentration <= 0:
            raise ThermoError("strand concentration must be positive")
        denominator = self.dS + R_CAL * math.log(strand_concentration / 4.0)
        if denominator == 0:
            raise ThermoError("degenerate entropy term; cannot compute Tm")
        return (self.dH * 1000.0) / denominator - 273.15


def _terminal_au_count(sequence: str) -> int:
    """How many of the two helix ends are closed by an A-U pair."""
    return int(sequence[0] in _AU_BASES) + int(sequence[-1] in _AU_BASES)


def duplex_thermo(sequence: str) -> DuplexThermo:
    """Thermodynamics of ``sequence`` paired with its perfect complement.

    ``sequence`` may be given as RNA or DNA; U is normalised to T.
    """
    seq = normalise(sequence, name="duplex sequence", allow_n=False)
    if len(seq) < 2:
        raise ThermoError(
            f"a duplex needs at least 2 base pairs, got {len(seq)}: {seq!r}"
        )

    dH, dS, dG = INIT
    for index in range(len(seq) - 1):
        step = seq[index : index + 2]
        try:
            h, s, g = NN_PARAMS[step]
        except KeyError:  # pragma: no cover - normalise() already restricts the alphabet
            raise ThermoError(f"no nearest-neighbour parameters for step {step!r}")
        dH += h
        dS += s
        dG += g

    ends = _terminal_au_count(seq)
    if ends:
        h, s, g = TERMINAL_AU
        dH += h * ends
        dS += s * ends
        dG += g * ends

    return DuplexThermo(sequence=seq, dH=dH, dS=dS, dG37=dG)


def seed_pairing_stability(seed_or_site: str) -> float:
    """Seed Pairing Stability: dG37 of the 7-bp seed duplex, kcal/mol.

    Defined by Garcia et al. (2011). This is the quantity in the third column of
    siSPOTR's POTS table.

    Orientation does not matter here and that is a *property*, not an oversight:
    nearest-neighbour thermodynamics is reverse-complement symmetric, so SPS of a
    7-mer equals SPS of its reverse complement. That symmetry is a cheap correctness
    check -- POTS, by contrast, is strand-specific and asymmetric. See
    docs/pots_validation_spec.md.
    """
    return duplex_thermo(seed_or_site).dG37


def is_reverse_complement_symmetric(sequence: str, tolerance: float = 1e-9) -> bool:
    """True when dG37 is unchanged by reverse-complementing. Always true if correct."""
    forward = duplex_thermo(sequence).dG37
    reverse = duplex_thermo(reverse_complement(normalise(sequence))).dG37
    return abs(forward - reverse) <= tolerance
