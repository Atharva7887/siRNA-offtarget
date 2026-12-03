"""Licence clearance, enforced in code rather than in a document (§5.1).

The 2026-12-03 policy decision permits research-only components during the current
research/testing phase. The risk that creates is not legal, it is organisational:
**"we used ViennaRNA for research" quietly becomes "we shipped ViennaRNA"** unless
something refuses.

Two gates, because one is trivially bypassed:

1. **Declaration.** `compliance.research_only_enabled` lists the research-only
   components a run may use. In a deliverable phase that list must be empty.
2. **Use.** Every call site of a research-only component calls `require_component`,
   which refuses unless that component is *both* declared *and* permitted by the phase.

Gate 1 alone is bypassed by simply not declaring. Gate 2 alone leaves no reviewable
statement of what a run depended on. Together, a research-only component cannot be used
silently and cannot be shipped by accident.

This file is the registry. `third_party/LICENCES.md` is the reasoning; this is the part
that executes.
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass
from typing import Literal

#: Phases. `research` permits research-only components; `deliverable` forbids them.
Phase = Literal["research", "deliverable"]

PHASES: tuple[Phase, ...] = ("research", "deliverable")


class ClearanceError(RuntimeError):
    """Raised when a component is used outside the clearance it has."""


@dataclass(frozen=True)
class Component:
    """A third-party component whose licence constrains how it may be used."""

    name: str
    why_restricted: str
    #: What to use instead when a deliverable is in scope. Naming it here is what makes
    #: the swap a decision already taken rather than one deferred to ship day.
    clean_alternative: str

    def refusal(self, phase: Phase) -> str:
        return (
            f"component {self.name!r} is research-only and cannot be used in the "
            f"{phase!r} phase.\n"
            f"  why: {self.why_restricted}\n"
            f"  use instead: {self.clean_alternative}\n"
            "See third_party/LICENCES.md. If this is genuinely still research, set "
            "compliance.phase: research -- but never in config/mode_client.yaml."
        )


#: Components that may be used for research but must not reach a deliverable.
#: Keyed by the short name used in `compliance.research_only_enabled`.
RESEARCH_ONLY: dict[str, Component] = {
    "viennarna": Component(
        name="viennarna",
        why_restricted=(
            "bespoke licence with no SPDX id; redistribution barred for any fee beyond "
            "media cost, and including it in a commercial product requires contacting "
            "the authors. Its bundled naview.c is non-commercial only and bioconda "
            "ships it inside libRNA.a."
        ),
        clean_alternative=(
            "EternaFold (BSD-3), or a ViennaRNA built with --disable-naview once the "
            "commercial terms are settled in writing"
        ),
    ),
    "nupack": Component(
        name="nupack",
        why_restricted=(
            "non-commercial academic licence, requires an active subscription, and "
            "bans GUIs and web applications even in research"
        ),
        clean_alternative="EternaFold (BSD-3)",
    ),
    "cmsirnadb": Component(
        name="cmsirnadb",
        why_restricted=(
            "CC-BY-NC-ND 4.0. The NC bar is lifted for research, but ND still forbids "
            "derivative datasets, so it may be read and cited but not transformed"
        ),
        clean_alternative=(
            "siRNA-Features (MIT) for chemistry vocabulary; cite CMsiRNAdb rather than "
            "deriving from it"
        ),
    ),
    "alphagenome2": Component(
        name="alphagenome2",
        why_restricted=(
            "non-commercial research API; commercial access is private-preview only "
            "and the model is stated to be for research use only"
        ),
        clean_alternative=(
            "nothing -- and note the licence was never the main objection. It models "
            "DNA-variant effects on transcription, not RNA-level knockdown, so it is "
            "the wrong layer of biology for this pipeline regardless of licence"
        ),
    ),
}


def known_components() -> tuple[str, ...]:
    return tuple(sorted(RESEARCH_ONLY))


def validate_declared(names: Iterable[str]) -> list[str]:
    """Normalise and check a declared list, rejecting anything unrecognised.

    A typo must not silently disable the guard: an unknown name is an error, not an
    ignored entry.
    """
    cleaned = []
    for raw in names:
        name = raw.strip().lower()
        if name not in RESEARCH_ONLY:
            raise ClearanceError(
                f"unknown research-only component {raw!r}. Known components: "
                f"{', '.join(known_components())}. If this is a new component, add it "
                "to sirna_ot.compliance.RESEARCH_ONLY and to third_party/LICENCES.md "
                "in the same change."
            )
        cleaned.append(name)
    duplicates = {n for n in cleaned if cleaned.count(n) > 1}
    if duplicates:
        raise ClearanceError(
            f"research_only_enabled lists {sorted(duplicates)} more than once"
        )
    return cleaned


def assert_phase_allows(phase: Phase, declared: Iterable[str]) -> None:
    """Gate 1. A deliverable phase may not declare any research-only component."""
    declared = list(declared)
    if phase == "deliverable" and declared:
        components = [RESEARCH_ONLY[name] for name in declared]
        detail = "\n\n".join(component.refusal(phase) for component in components)
        raise ClearanceError(
            "this configuration is for a DELIVERABLE but enables research-only "
            f"component(s): {', '.join(declared)}.\n\n{detail}"
        )


def require_component(config, name: str) -> None:
    """Gate 2. Call this at the point of use, before invoking the component.

    Refuses unless the component is both declared in config and permitted by the phase.
    Declaring without using is harmless; using without declaring is the failure this
    prevents, because it leaves no record of what a result depended on.
    """
    key = name.strip().lower()
    if key not in RESEARCH_ONLY:
        return  # not restricted; nothing to enforce
    component = RESEARCH_ONLY[key]
    compliance = getattr(config, "compliance", None)
    if compliance is None:
        raise ClearanceError(
            f"cannot use {key!r}: this config has no compliance block, so there is no "
            "record of whether research-only components are permitted."
        )
    if compliance.phase == "deliverable":
        raise ClearanceError(component.refusal(compliance.phase))
    if key not in compliance.research_only_enabled:
        raise ClearanceError(
            f"component {key!r} is research-only and was not declared for this run.\n"
            f"  why it is restricted: {component.why_restricted}\n"
            f"Add it to compliance.research_only_enabled to use it. Declaring it is "
            "what puts the dependency on the record, so results that rely on it can be "
            "found again and re-derived before anything ships."
        )


def results_disclaimer(declared: Iterable[str]) -> str | None:
    """One line for a provenance record and for the top of a report.

    Returns None when nothing restricted was used, so a clean run says nothing rather
    than carrying a disclaimer nobody needs to read.
    """
    declared = sorted(set(declared))
    if not declared:
        return None
    return (
        "These results depend on research-only component(s): "
        f"{', '.join(declared)}. They were produced under a research licence and must "
        "be re-derived with a cleared alternative before use in a client deliverable."
    )


# --------------------------------------------------------------------------- #
# Clearance report
# --------------------------------------------------------------------------- #


@dataclass(frozen=True)
class Clearance:
    """Whether a configuration could lawfully produce a client deliverable.

    The point is to make "the commercial line is clean" a *provable statement about a
    configuration* rather than a convention about which branch someone was on. A branch
    cannot be checked by a test; this can.
    """

    mode: str
    phase: str
    research_only_enabled: tuple[str, ...]
    deliverable_safe: bool
    blockers: tuple[str, ...]
    disclaimer: str | None

    def to_dict(self) -> dict[str, object]:
        return {
            "mode": self.mode,
            "phase": self.phase,
            "research_only_enabled": list(self.research_only_enabled),
            "deliverable_safe": self.deliverable_safe,
            "blockers": list(self.blockers),
            "disclaimer": self.disclaimer,
        }

    def render(self) -> str:
        lines = [
            f"mode                  {self.mode}",
            f"phase                 {self.phase}",
            "research-only enabled "
            + (", ".join(self.research_only_enabled) or "(none)"),
            "",
        ]
        if self.deliverable_safe:
            lines.append(
                "DELIVERABLE-SAFE: nothing research-only is enabled, so artefacts from "
                "this configuration carry no licence obligation beyond the "
                "distribution items in third_party/LICENCES.md."
            )
        else:
            lines.append("NOT DELIVERABLE-SAFE. Blockers:")
            lines.extend(f"  - {blocker}" for blocker in self.blockers)
            lines.append("")
            lines.append(
                "Artefacts produced under this configuration -- including any model "
                "weights fitted on features it computed -- must be re-derived with the "
                "cleared alternatives before they reach a client."
            )
        return "\n".join(lines)


def clearance(config) -> Clearance:
    """Assess one loaded configuration.

    Deliberately assesses the *configuration*, not the repository state, because that
    is the thing that determines what an artefact actually depended on.
    """
    compliance = getattr(config, "compliance", None)
    if compliance is None:
        return Clearance(
            mode=getattr(config, "mode", "?"),
            phase="(absent)",
            research_only_enabled=(),
            deliverable_safe=False,
            blockers=("configuration has no compliance block",),
            disclaimer=None,
        )
    enabled = tuple(compliance.research_only_enabled)
    blockers = tuple(
        f"{name}: {RESEARCH_ONLY[name].why_restricted} "
        f"-> use {RESEARCH_ONLY[name].clean_alternative}"
        for name in enabled
    )
    return Clearance(
        mode=getattr(config, "mode", "?"),
        phase=compliance.phase,
        research_only_enabled=enabled,
        deliverable_safe=not enabled,
        blockers=blockers,
        disclaimer=results_disclaimer(enabled),
    )
