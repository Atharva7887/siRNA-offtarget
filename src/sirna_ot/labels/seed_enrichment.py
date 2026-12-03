"""Seed-enrichment labelling (§5.2) -- the preferred strategy.

The question is not "how many transcripts fell" but "did the transcripts carrying a
seed complement to this guide fall **more than comparable transcripts that do not**".
That is lower-dimensional, more robust to batch, and mechanism-specific: a batch effect
has no reason to prefer seed-bearing transcripts.

Two separable pieces, deliberately
----------------------------------
**Annotation** -- which transcripts carry a seed match. §5 says to integrate
*SeedMatchR* here rather than reimplement it, so `SeedMatchRAnnotator` drives the real
R package as a subprocess behind our own interface (§7's integration rule: wrap every
third-party tool so it can be swapped without touching model code). Two other
annotators implement the same interface: our already-validated internal seed route, and
a dataset's own supplied column. They are not interchangeable in provenance, and each
one says which it is, so a report can never imply SeedMatchR was used when it was not.

**The statistic** -- whether those transcripts are enriched among the downregulated.
That is ours, and it is stratified by baseline expression. In DeepRNAi the share of
transcripts carrying a seed match falls from 30.1% in the lowest expression decile to
15.0% in the highest, so an unstratified test silently compares seed-bearing
transcripts against a more highly expressed background. `enrichment()` reports the
stratified (Mantel-Haenszel) estimate and the naive one side by side, because the gap
between them is the evidence that the stratification was needed.
"""

from __future__ import annotations

import json
import math
import shutil
import subprocess
import tempfile
from collections import defaultdict
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Protocol, runtime_checkable

from sirna_ot.enumerate.seed import SEED_SITE_CLASSES, classify_seed_sites
from sirna_ot.labels.de import DeThresholds, ExpressionStrata
from sirna_ot.labels.records import LabelError, Measurement


class SeedAnnotationError(LabelError):
    pass


@runtime_checkable
class SeedAnnotator(Protocol):
    """Decides, per transcript, whether it carries a seed complement to the guide.

    Returns the best site class found (one of `SEED_SITE_CLASSES`) or `None`. Returning
    the class rather than a bool keeps the hierarchy available: 8mer and 6mer sites are
    not equally repressive, and a later strategy may want to weight them.
    """

    name: str
    provenance: str

    def annotate(
        self, guide: str, regions: Mapping[str, str]
    ) -> dict[str, str | None]: ...

    def describe(self) -> dict[str, Any]: ...


@dataclass(frozen=True)
class InternalSeedAnnotator:
    """Our own seed route (`enumerate/seed.py`), validated in Phase 1.

    Present so the enrichment statistic can be exercised, tested and compared without
    an R toolchain -- **not** as a substitute for SeedMatchR where §5 asks for it. Its
    `provenance` says so, and the sensitivity report prints it.
    """

    seed_start: int = 2
    seed_end: int = 8
    include_classes: tuple[str, ...] = SEED_SITE_CLASSES
    name: str = "internal_seed_route"
    provenance: str = "sirna_ot.enumerate.seed (ours, Phase 1; not SeedMatchR)"

    def annotate(self, guide: str, regions: Mapping[str, str]) -> dict[str, str | None]:
        rank = {name: i for i, name in enumerate(SEED_SITE_CLASSES)}
        out: dict[str, str | None] = {}
        for transcript_id, region in regions.items():
            if not region:
                out[transcript_id] = None
                continue
            sites = classify_seed_sites(
                guide,
                region,
                seed_start=self.seed_start,
                seed_end=self.seed_end,
                include_classes=self.include_classes,
            )
            out[transcript_id] = (
                min((s.site_class for s in sites), key=lambda c: rank[c])
                if sites
                else None
            )
        return out

    def describe(self) -> dict[str, Any]:
        return {
            "annotator": self.name,
            "provenance": self.provenance,
            "seed_window": [self.seed_start, self.seed_end],
            "classes": list(self.include_classes),
        }


@dataclass(frozen=True)
class SuppliedSeedAnnotator:
    """A seed annotation that came with the dataset.

    DeepRNAi ships a `best_match_type` column. Using it is legitimate and cheap, but it
    is **someone else's annotation**, computed with their seed definition against their
    transcript set. `provenance` records that so a report cannot present it as ours,
    and so a disagreement with our own route is visible rather than averaged away.
    """

    table: Mapping[str, Mapping[str, str | None]]
    name: str = "supplied"
    provenance: str = "third-party annotation shipped with the dataset"

    def annotate(self, guide: str, regions: Mapping[str, str]) -> dict[str, str | None]:
        per_guide = self.table.get(guide.upper())
        if per_guide is None:
            raise SeedAnnotationError(
                f"no supplied annotation for guide {guide!r}. A supplied annotator "
                "cannot fall back to computing one -- that would mix two provenances "
                "inside a single label."
            )
        return {t: per_guide.get(t) for t in regions}

    def describe(self) -> dict[str, Any]:
        return {
            "annotator": self.name,
            "provenance": self.provenance,
            "guides_covered": len(self.table),
        }


#: The R driver, kept beside this module so it is versioned and runnable by hand.
SEEDMATCHR_SCRIPT = Path(__file__).with_name("seedmatchr.R")


@dataclass(frozen=True)
class SeedMatchRAnnotator:
    """SeedMatchR (MIT, Eli Lilly) driven as an arm's-length R subprocess.

    §5: "Integrate SeedMatchR here rather than reimplementing." The adapter keeps the R
    package behind our interface so it can be swapped without touching anything
    downstream, and so its absence is a clear, reported condition rather than a silent
    fallback to a different method. If R or the package is missing, `available()` is
    False and the caller must choose another annotator **explicitly** -- this class
    never substitutes one, because a label computed by a different method under the
    same name is exactly the sort of thing that survives into a report unnoticed.

    Verified against SeedMatchR 2.0.0 on 2026-12-03. Two findings from that check are
    load-bearing and are enforced in `seedmatchr.R` rather than left to a reader:

    * **It reverse-complements the guide internally.** Passing a pre-complemented guide
      would mirror every coordinate and produce plausible, wrong sites.
    * **It drops zero-hit sequences from its output.** A naive join would therefore
      lose every transcript with no site -- precisely the negatives an enrichment test
      needs. The driver re-indexes against the input ids and fills `None`.

    Its seed conventions were also checked against our own Phase-1 route and agree on
    all four canonical classes; `tests/test_labels.py` asserts that rather than
    trusting it.
    """

    rscript: str = "Rscript"
    script_path: Path = SEEDMATCHR_SCRIPT
    timeout_s: int = 1800
    name: str = "seedmatchr"
    provenance: str = "SeedMatchR 2.0.0 (MIT, Eli Lilly), invoked as an R subprocess"

    def available(self) -> bool:
        binary = shutil.which(self.rscript)
        if binary is None:
            return False
        try:
            probe = subprocess.run(
                [binary, "--vanilla", "-e",
                 'cat(requireNamespace("SeedMatchR", quietly=TRUE))'],
                capture_output=True,
                text=True,
                timeout=180,
            )
        except (OSError, subprocess.SubprocessError):
            return False
        return "TRUE" in probe.stdout

    def annotate(self, guide: str, regions: Mapping[str, str]) -> dict[str, str | None]:
        if not regions:
            return {}
        binary = shutil.which(self.rscript)
        if binary is None:
            raise SeedAnnotationError(
                f"{self.rscript!r} is not on PATH. SeedMatchR needs R; on the compute "
                "pod it lives at /workspace/siRNA/env/bin/Rscript. Choose a different "
                "annotator explicitly rather than letting this fall back silently."
            )
        if not self.script_path.exists():
            raise SeedAnnotationError(f"missing R driver: {self.script_path}")

        with tempfile.TemporaryDirectory(prefix="sirna_ot_seedmatchr_") as tmp:
            tmp_path = Path(tmp)
            payload = tmp_path / "in.json"
            result_path = tmp_path / "out.json"
            payload.write_text(
                json.dumps({"guide": guide, "regions": dict(regions)}, sort_keys=True),
                encoding="utf-8",
            )
            # --vanilla: a user .Rprofile or .RData could otherwise print into stdout
            # or change options under us.
            process = subprocess.run(
                [binary, "--vanilla", str(self.script_path), str(payload),
                 str(result_path)],
                capture_output=True,
                text=True,
                timeout=self.timeout_s,
            )
            if process.returncode != 0 or not result_path.exists():
                raise SeedAnnotationError(
                    f"SeedMatchR failed (exit {process.returncode}).\n"
                    f"stdout: {process.stdout.strip()[:2000]}\n"
                    f"stderr: {process.stderr.strip()[:2000]}"
                )
            parsed = json.loads(result_path.read_text(encoding="utf-8"))

        missing = sorted(set(regions) - set(parsed))
        if missing:
            raise SeedAnnotationError(
                f"SeedMatchR returned no entry for {len(missing)} transcript(s), e.g. "
                f"{missing[:5]}. Treating a missing entry as 'no seed match' would "
                "inflate the negative set, so this is an error rather than a default."
            )
        return {
            key: (value if value not in (None, "NA", "") else None)
            for key, value in parsed.items()
        }

    def describe(self) -> dict[str, Any]:
        return {
            "annotator": self.name,
            "provenance": self.provenance,
            "driver": str(self.script_path),
            "available": self.available(),
            "settings": {
                "max.mismatch": 0,
                "with.indels": False,
                "fixed": True,
                "res.format": "data.frame",
            },
        }


@dataclass(frozen=True)
class EnrichmentResult:
    """Seed enrichment for one labelling unit.

    `odds_ratio_stratified` is the headline. `odds_ratio_naive` is reported beside it
    precisely so the difference is visible: that difference is the expression confound,
    and hiding it would make the stratification look like a formality.
    """

    n_seed: int
    n_no_seed: int
    down_seed: int
    down_no_seed: int
    odds_ratio_naive: float | None
    odds_ratio_stratified: float | None
    log_odds_stratified: float | None
    se_log_odds: float | None
    per_stratum: tuple[dict[str, Any], ...] = field(default_factory=tuple)
    #: True when the Mantel-Haenszel denominator was zero -- every stratum perfectly
    #: separated -- and a 0.5 continuity correction was applied to recover a finite
    #: estimate. Reported because the value is then a lower bound, not a point estimate.
    continuity_corrected: bool = False

    @property
    def score(self) -> float:
        """The label value: log odds ratio, 0 when undefined.

        0 is the correct neutral value -- it means "no enrichment" -- and it keeps the
        label finite, which the metrics layer requires.
        """
        if self.log_odds_stratified is None or not math.isfinite(
            self.log_odds_stratified
        ):
            return 0.0
        return self.log_odds_stratified

    @property
    def is_defined(self) -> bool:
        return self.log_odds_stratified is not None and math.isfinite(
            self.log_odds_stratified
        )

    def describe(self) -> dict[str, Any]:
        return {
            "n_seed": self.n_seed,
            "n_no_seed": self.n_no_seed,
            "down_seed": self.down_seed,
            "down_no_seed": self.down_no_seed,
            "odds_ratio_naive": self.odds_ratio_naive,
            "odds_ratio_stratified": self.odds_ratio_stratified,
            "log_odds_stratified": self.log_odds_stratified,
            "se_log_odds": self.se_log_odds,
            "defined": self.is_defined,
            "continuity_corrected": self.continuity_corrected,
        }


def _odds_ratio(a: int, b: int, c: int, d: int) -> float | None:
    """Odds ratio with a Haldane-Anscombe 0.5 correction when a cell is empty.

    Without the correction a single empty cell yields 0 or infinity, which then
    propagates into every downstream mean. The correction is applied **only** when
    needed and the fact is recoverable from the cell counts, which are kept.
    """
    if min(a, b, c, d) == 0:
        a, b, c, d = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    if b == 0 or c == 0:
        return None
    denominator = b * c
    if denominator == 0:
        return None
    return (a * d) / denominator


def enrichment(
    measurements: Sequence[Measurement],
    seed_status: Mapping[str, str | None],
    thresholds: DeThresholds,
    strata: ExpressionStrata,
) -> EnrichmentResult:
    """Is the seed-bearing set enriched among the downregulated, within expression strata?

    Mantel-Haenszel across strata. Transcripts with no seed annotation are treated as
    seed-negative; a transcript **missing from `seed_status` entirely** is dropped, not
    assumed negative, because "not annotated" and "annotated as absent" are different
    statements and conflating them inflates the negative set.
    """
    per_stratum: dict[int, list[int]] = defaultdict(lambda: [0, 0, 0, 0])
    totals = [0, 0, 0, 0]  # down&seed, nodown&seed, down&noseed, nodown&noseed

    for m in measurements:
        if m.is_on_target:
            continue
        if m.transcript_id not in seed_status:
            continue
        has_seed = seed_status[m.transcript_id] is not None
        is_down = thresholds.calls(m)
        cell = (0 if is_down else 1) + (0 if has_seed else 2)
        per_stratum[strata.bin_of(m.baseline_expression)][cell] += 1
        totals[cell] += 1

    naive = _odds_ratio(totals[0], totals[1], totals[2], totals[3])

    # Only strata containing **both** exposure groups carry information about seed
    # status. A stratum holding seed-bearing transcripts alone cannot compare them to
    # anything, so it is dropped rather than corrected -- correcting it would fabricate
    # a comparison the data never made. This is what makes the estimator behave
    # correctly when seed status is confounded with expression: every stratum is
    # degenerate, all are dropped, and the result is honestly undefined.
    informative = {
        b: cells
        for b, cells in per_stratum.items()
        if (cells[0] + cells[1]) > 0 and (cells[2] + cells[3]) > 0
    }

    def _mantel_haenszel(adjust: float) -> tuple[float, float, list[dict[str, Any]]]:
        numerator = denominator = 0.0
        rows: list[dict[str, Any]] = []
        for bin_index in sorted(informative):
            a_, b_, c_, d_ = informative[bin_index]
            aa, bb, cc, dd = a_ + adjust, b_ + adjust, c_ + adjust, d_ + adjust
            n = aa + bb + cc + dd
            numerator += (aa * dd) / n
            denominator += (bb * cc) / n
            rows.append(
                {
                    "bin": bin_index,
                    "down_seed": a_,
                    "not_down_seed": b_,
                    "down_no_seed": c_,
                    "not_down_no_seed": d_,
                    "odds_ratio": _odds_ratio(a_, b_, c_, d_),
                }
            )
        return numerator, denominator, rows

    numerator, denominator, rows = _mantel_haenszel(0.0)
    corrected = False
    if informative and ((numerator > 0) != (denominator > 0)):
        # Exactly one side is zero: perfect separation, in one direction or the other.
        # The down-calls are entirely seed-borne (denominator 0) or entirely seed-free
        # (numerator 0). Both are among the *strongest* signals the data can carry, and
        # both leave the uncorrected ratio at 0 or infinity, whose log is undefined --
        # which would score them 0, identical to a compound showing nothing at all, and
        # precisely backwards. A 0.5 continuity correction recovers a finite bound and
        # the flag records that the value is a bound rather than a point estimate.
        #
        # The condition is "exactly one", not "either": when *both* sides are zero the
        # stratum simply saw no down-calls, and correcting it would conjure an odds
        # ratio out of a comparison that never happened. That case stays undefined.
        numerator, denominator, rows = _mantel_haenszel(0.5)
        corrected = True

    stratified = numerator / denominator if denominator > 0 else None
    log_odds = (
        math.log(stratified) if stratified and stratified > 0 else None
    )
    # Robins-Breslow-Greenland would be the rigorous SE; the simple binomial one is
    # enough for a label value and is reported as what it is.
    se = None
    if all(totals):
        se = math.sqrt(sum(1.0 / v for v in totals))

    return EnrichmentResult(
        n_seed=totals[0] + totals[1],
        n_no_seed=totals[2] + totals[3],
        down_seed=totals[0],
        down_no_seed=totals[2],
        odds_ratio_naive=naive,
        odds_ratio_stratified=stratified,
        log_odds_stratified=log_odds,
        se_log_odds=se,
        per_stratum=tuple(rows),
        continuity_corrected=corrected,
    )
