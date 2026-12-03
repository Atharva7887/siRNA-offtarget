"""The Level-2 data model: what a compound *is*, and what was measured.

Phase 3 turns differential expression into a label. Everything that can quietly
corrupt that conversion is represented here as structure rather than convention.

Three things this module refuses to let happen
----------------------------------------------
1. **A 21-mer is not a compound identity.** A single GNA nucleotide at position 7 of
   the antisense strand mitigated off-target effects with potency maintained (Egli,
   Schlegel & Manoharan, *RNA* 29(4):402-414, 2023). Two records carrying an identical
   sequence can therefore legitimately carry **opposite** labels. `CompoundRecord`
   keys on (sequence, chemistry, format), and the loader raises when two records share
   a sequence, disagree on outcome, and record no chemistry -- because at that point
   the data cannot say whether it is looking at one molecule measured twice or two
   different molecules.

2. **"Not recorded" is not "none".** `Chemistry(label=None)` means *we were not told*;
   it is not a synonym for unmodified. Collapsing the two is the bug that makes rule 1
   unenforceable, so `is_recorded` is a property and `None` never compares equal to a
   real label.

3. **A condition is not a nuisance to be averaged out.** Dose and cell system are
   covariates (§5). `Condition` is part of the measurement key, so there is no code
   path that averages a compound across cell systems -- not because a comment forbids
   it, but because the key does not exist to do it with.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field, replace
from typing import Any

#: Sentinel used in rendered keys for a field that was not recorded. Deliberately not
#: an empty string: an empty string is a value someone could have supplied.
NOT_RECORDED = "<unrecorded>"


class LabelError(ValueError):
    """Base class for every Phase-3 refusal."""


class ChemistryConflictError(LabelError):
    """Two records share a sequence, disagree on outcome, and record no chemistry.

    This is the Egli/Manoharan case arriving as a data-integrity failure rather than
    as a modelling nuisance. It is unrecoverable at load time *on purpose*: silently
    merging the records invents a compound that was never synthesised, and silently
    keeping both teaches a model that one sequence has two truths.
    """


class ReplicateConflictError(LabelError):
    """Records identical in molecule, condition and replicate, but not in outcome.

    Distinct from `ChemistryConflictError`: here chemistry *is* recorded and matches,
    so chemistry cannot be the explanation. Something upstream duplicated a row or
    lost a key.
    """


@dataclass(frozen=True, slots=True)
class Chemistry:
    """Positional chemical modification of a duplex. A **key**, not a feature.

    It appears in `CompoundRecord.identity_key` rather than only in a feature vector,
    because it changes what the molecule *is*. A model may also consume it as a
    feature later; that is a separate use and does not replace this one.
    """

    #: Vocabulary term for the modification pattern. `None` means **not recorded**.
    label: str | None = None
    #: Which vocabulary `label` is drawn from, so two datasets' labels are not
    #: silently assumed to mean the same thing.
    scheme: str | None = None
    #: Per-position encoding where a dataset supplies one, 5'->3' along the guide.
    #: Phase 4's `features/chemistry.py` will consume this; Phase 3 only keys on it.
    positional: tuple[str, ...] | None = None

    @property
    def is_recorded(self) -> bool:
        """True only when the dataset actually told us the chemistry."""
        return self.label is not None or self.positional is not None

    @property
    def key(self) -> str:
        if self.positional is not None:
            return f"{self.scheme or 'positional'}:{''.join(self.positional)}"
        if self.label is not None:
            return f"{self.scheme or 'label'}:{self.label}"
        return NOT_RECORDED

    def describe(self) -> dict[str, Any]:
        return {
            "label": self.label,
            "scheme": self.scheme,
            "positional": list(self.positional) if self.positional else None,
            "recorded": self.is_recorded,
        }


#: A chemistry that was not reported. Named so call sites read as a statement of
#: ignorance rather than an accidental default.
UNRECORDED_CHEMISTRY = Chemistry()


@dataclass(frozen=True, slots=True)
class Dose:
    """Administered dose. `None` for the whole object means **not recorded**.

    Off-target burden is steeply dose-dependent (§5), so a dataset without dose cannot
    support a dose-conditioned claim. `LabelConfig` checks for that rather than
    quietly conditioning on a column of `None`.
    """

    value: float
    unit: str

    def __post_init__(self) -> None:
        if self.value <= 0:
            raise LabelError(f"dose must be positive, got {self.value}")
        if not self.unit.strip():
            raise LabelError("dose must carry a unit; a bare number is not a dose")

    @property
    def key(self) -> str:
        return f"{self.value:g}{self.unit}"


@dataclass(frozen=True, slots=True)
class Condition:
    """The experimental context a measurement was taken in.

    This is part of the measurement key. Two measurements of one compound in HepG2 and
    Huh7 are two measurements, not one noisy measurement -- §10 lists averaging them
    as an anti-pattern, and the way to make that unavailable is to key on it.
    """

    cell_system: str
    dose: Dose | None = None
    timepoint: str | None = None
    platform: str | None = None
    #: Free-form extras (transfection format, assay version). Included in the key.
    extra: Mapping[str, str] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if not self.cell_system.strip():
            raise LabelError(
                "a condition needs a cell system: a measurable off-target set is "
                "condition-specific, so an unnamed context cannot be reasoned about"
            )

    @property
    def key(self) -> tuple[str, ...]:
        extras = tuple(f"{k}={v}" for k, v in sorted(self.extra.items()))
        return (
            self.cell_system,
            self.dose.key if self.dose else NOT_RECORDED,
            self.timepoint or NOT_RECORDED,
            self.platform or NOT_RECORDED,
        ) + extras

    @property
    def label(self) -> str:
        return "|".join(self.key)

    def describe(self) -> dict[str, Any]:
        return {
            "cell_system": self.cell_system,
            "dose": {"value": self.dose.value, "unit": self.dose.unit}
            if self.dose
            else None,
            "timepoint": self.timepoint,
            "platform": self.platform,
            "extra": dict(sorted(self.extra.items())),
        }


@dataclass(frozen=True, slots=True)
class CompoundRecord:
    """One synthesised molecule.

    `compound_id` is the dataset's own identifier. `identity_key` is what *we* treat as
    the molecule's identity, and it is deliberately **not** the sequence alone.
    """

    compound_id: str
    guide: str
    chemistry: Chemistry = UNRECORDED_CHEMISTRY
    passenger: str | None = None
    #: Delivery/duplex format where a dataset distinguishes one. Part of identity: a
    #: dataset that reports two formats of one sequence is reporting two things.
    format: str | None = None
    #: Synthesis batch. **Not** part of identity -- this is the replicate key, and
    #: combining over it is the one legitimate averaging operation (§5).
    synthesis: str | None = None
    #: Programme/campaign. Project-disjoint splits are the headline (§6.3), and this is
    #: what they key on. Never defaulted to `compound_id`: that would silently turn a
    #: project split into a compound split.
    project_id: str | None = None
    #: Intended target, excluded from off-target labels.
    target_gene: str | None = None
    target_transcript_id: str | None = None

    def __post_init__(self) -> None:
        if not self.compound_id.strip():
            raise LabelError("every compound record needs an id")
        if not self.guide.strip():
            raise LabelError(f"compound {self.compound_id} has no guide sequence")
        bad = set(self.guide.upper()) - set("ACGUTN")
        if bad:
            raise LabelError(
                f"compound {self.compound_id} guide contains non-nucleotide "
                f"characters: {sorted(bad)}"
            )

    @property
    def identity_key(self) -> tuple[str, str, str]:
        """What makes this molecule itself.

        Sequence **plus chemistry plus format**. Two records sharing this key are
        replicates of one molecule; two records sharing only the sequence are
        different molecules that happen to be built on it.
        """
        return (self.guide.upper(), self.chemistry.key, self.format or NOT_RECORDED)

    @property
    def sequence_key(self) -> str:
        return self.guide.upper()

    def describe(self) -> dict[str, Any]:
        return {
            "compound_id": self.compound_id,
            "guide": self.guide,
            "passenger": self.passenger,
            "chemistry": self.chemistry.describe(),
            "format": self.format,
            "synthesis": self.synthesis,
            "project_id": self.project_id,
            "target_gene": self.target_gene,
            "target_transcript_id": self.target_transcript_id,
        }


@dataclass(frozen=True, slots=True)
class Measurement:
    """One measured (compound, condition, transcript) outcome.

    The unit of Level-2 ground truth. `log2fc` and `padj` come from whatever DE tool
    produced them; we do not re-run DE, we ingest its output and say so.
    """

    compound_id: str
    condition: Condition
    transcript_id: str
    log2fc: float
    padj: float
    #: Baseline expression in the *assayed* system. Drives both the expression filter
    #: and the detection-power correction, so it is required, not optional: a
    #: measurement whose baseline is unknown cannot be power-corrected and must not be
    #: silently treated as if it had been.
    baseline_expression: float
    gene_name: str | None = None
    #: Replicate key within one condition (synthesis batch, technical repeat).
    replicate: str | None = None
    #: True when this transcript is the compound's intended target. Off-target labels
    #: exclude it; keeping the flag rather than dropping the row means the on-target
    #: effect stays auditable.
    is_on_target: bool = False

    def __post_init__(self) -> None:
        if self.padj < 0.0 or self.padj > 1.0:
            raise LabelError(
                f"{self.compound_id}/{self.transcript_id}: padj {self.padj} is not a "
                "probability. A DE table with out-of-range adjusted p-values has been "
                "mangled upstream."
            )
        if self.log2fc != self.log2fc:
            raise LabelError(
                f"{self.compound_id}/{self.transcript_id}: log2fc is NaN. Drop the row "
                "upstream with a stated reason rather than passing NaN into a label."
            )
        if self.baseline_expression < 0:
            raise LabelError(
                f"{self.compound_id}/{self.transcript_id}: negative baseline expression"
            )

    @property
    def key(self) -> tuple[Any, ...]:
        return (self.compound_id, self.condition.key, self.transcript_id)


def _outcome_vector(
    measurements: Iterable[Measurement], log2fc_threshold: float, padj_threshold: float
) -> dict[str, bool]:
    """The binary down-call per transcript -- the thing two records can disagree about."""
    return {
        m.transcript_id: (m.log2fc < -log2fc_threshold and m.padj < padj_threshold)
        for m in measurements
    }


@dataclass(frozen=True)
class SequenceCollision:
    """A record of two molecules that share a guide sequence. Not an error by itself."""

    guide: str
    compound_ids: tuple[str, ...]
    identity_keys: tuple[tuple[str, str, str], ...]
    chemistries_recorded: bool
    disagreements: int
    compared: int

    def describe(self) -> dict[str, Any]:
        return {
            "guide": self.guide,
            "compound_ids": list(self.compound_ids),
            "distinct_identities": len(set(self.identity_keys)),
            "chemistries_recorded": self.chemistries_recorded,
            "transcripts_compared": self.compared,
            "label_disagreements": self.disagreements,
            "disagreement_rate": (
                self.disagreements / self.compared if self.compared else None
            ),
        }
