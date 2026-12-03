"""The sensitivity report (§5 acceptance): how far do conclusions move across strategies?

The acceptance criterion has two halves. `build_strategy` satisfies the first -- the
strategy is one config line. This module satisfies the second: a report that shows what
changes when that line changes.

A table of four numbers would not satisfy it. What a reviewer needs to know is whether
the *conclusion* is strategy-dependent, so the report answers four questions:

1. **Do the strategies rank compounds the same way?** Spearman between unit-level label
   values. High agreement means the choice is cosmetic; low agreement means the headline
   result is an artefact of a decision made in a config file.
2. **Would the same compounds be flagged?** Top-k overlap. More decision-relevant than a
   correlation, because what ships is a shortlist.
3. **How much does the label move across conditions?** For compounds measured in more
   than one cell system. This is the empirical case for §5's refusal to average: if the
   spread across conditions rivals the spread across compounds, a single per-compound
   label is mostly noise.
4. **How much does chemistry move it?** For guide sequences carrying more than one
   chemistry. This is the Egli/Manoharan case measured on our own data rather than
   cited.
"""

from __future__ import annotations

import json
import math
import statistics
from collections import defaultdict
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any

from sirna_ot.baselines.metrics import _average_ranks
from sirna_ot.labels.assemble import (
    STRATEGY_NAMES,
    LabelConfig,
    LabelSet,
    build_strategy,
)
from sirna_ot.labels.dataset import LabelledDataset
from sirna_ot.labels.records import LabelError
from sirna_ot.labels.seed_enrichment import SeedAnnotator


def spearman(left: Sequence[float], right: Sequence[float]) -> float | None:
    """Rank correlation, ties averaged. `None` when either side is constant."""
    if len(left) != len(right):
        raise LabelError(f"spearman needs equal lengths, got {len(left)}/{len(right)}")
    if len(left) < 3:
        return None
    lr, rr = _average_ranks(left), _average_ranks(right)
    n = len(lr)
    mean_l, mean_r = sum(lr) / n, sum(rr) / n
    num = sum((a - mean_l) * (b - mean_r) for a, b in zip(lr, rr))
    den_l = math.sqrt(sum((a - mean_l) ** 2 for a in lr))
    den_r = math.sqrt(sum((b - mean_r) ** 2 for b in rr))
    if den_l == 0 or den_r == 0:
        return None
    return num / (den_l * den_r)


def _to_unit_level(label_set: LabelSet) -> dict[tuple[str, tuple[str, ...]], float]:
    """Collapse a transcript-level label set to (compound, condition) for comparison.

    This aggregates **transcripts within one unit**, which is counting, not averaging
    across conditions -- the condition stays in the key. Only done so the
    transcript-level strategy can be put on the same axis as the other three.
    """
    if label_set.unit == "compound_condition":
        return {(k[0], k[1]): v for k, v in label_set.values.items()}
    totals: dict[tuple[str, tuple[str, ...]], float] = defaultdict(float)
    for (compound_id, condition_key, _transcript), value in label_set.values.items():
        totals[(compound_id, condition_key)] += value
    return dict(totals)


@dataclass(frozen=True)
class SensitivityReport:
    strategies: dict[str, dict[str, Any]]
    agreement: tuple[dict[str, Any], ...]
    shortlist_overlap: tuple[dict[str, Any], ...]
    condition_sensitivity: dict[str, Any]
    chemistry_sensitivity: dict[str, Any]
    dataset: dict[str, Any]
    notes: tuple[str, ...] = ()

    def to_dict(self) -> dict[str, Any]:
        return {
            "dataset": self.dataset,
            "strategies": self.strategies,
            "agreement_spearman": list(self.agreement),
            "shortlist_overlap": list(self.shortlist_overlap),
            "condition_sensitivity": self.condition_sensitivity,
            "chemistry_sensitivity": self.chemistry_sensitivity,
            "notes": list(self.notes),
        }

    def render(self) -> str:
        lines: list[str] = []
        lines.append("=== label sensitivity report (§5 acceptance) ===")
        lines.append(
            f"dataset: {self.dataset.get('source')}  "
            f"[{self.dataset.get('licence')}]  "
            f"{self.dataset.get('n_compounds')} compounds, "
            f"{self.dataset.get('n_units')} (compound, condition) units, "
            f"{self.dataset.get('n_measurements')} measurements"
        )

        lines.append("\n-- the four strategies --")
        header = f"  {'strategy':<20} {'unit':<32} {'n':>9} {'mean':>10} {'min':>10} {'max':>10}"
        lines.append(header)
        for name in STRATEGY_NAMES:
            entry = self.strategies.get(name)
            if not entry:
                continue
            if "error" in entry:
                lines.append(f"  {name:<20} FAILED: {entry['error']}")
                continue
            lines.append(
                f"  {name:<20} {entry['unit']:<32} {entry['n_labels']:>9,} "
                f"{_fmt(entry['value_mean']):>10} {_fmt(entry['value_min']):>10} "
                f"{_fmt(entry['value_max']):>10}"
            )

        lines.append("\n-- do they rank compounds the same way? (Spearman, unit level) --")
        for entry in self.agreement:
            rho = entry["spearman"]
            lines.append(
                f"  {entry['a']:<20} vs {entry['b']:<20} "
                f"rho = {('undefined' if rho is None else f'{rho:+.3f}'):>9}  "
                f"(n = {entry['n']:,})"
            )

        lines.append("\n-- would the same compounds be shortlisted? (top-k overlap) --")
        for entry in self.shortlist_overlap:
            lines.append(
                f"  {entry['a']:<20} vs {entry['b']:<20} "
                f"top-{entry['k']}: {entry['overlap']}/{entry['k']} shared "
                f"({entry['jaccard']:.0%} Jaccard)"
            )

        cond = self.condition_sensitivity
        lines.append("\n-- how much does the label move across conditions? --")
        if cond.get("n_compounds", 0) == 0:
            lines.append("  no compound was measured in more than one condition")
        else:
            lines.append(
                f"  {cond['n_compounds']} compound(s) measured in >1 condition, "
                f"strategy '{cond['strategy']}'"
            )
            lines.append(
                f"  median within-compound spread across conditions : "
                f"{_fmt(cond['median_within_compound_range'])}"
            )
            lines.append(
                f"  spread across compounds (IQR)                   : "
                f"{_fmt(cond['between_compound_iqr'])}"
            )
            lines.append(f"  ratio within/between                            : "
                         f"{_fmt(cond['ratio'])}")
            lines.append(f"  {cond['verdict']}")

        chem = self.chemistry_sensitivity
        lines.append("\n-- how much does chemistry move it? --")
        if chem.get("n_pairs", 0) == 0:
            lines.append("  no guide sequence carried more than one chemistry")
        else:
            lines.append(
                f"  {chem['n_pairs']} comparable pair(s): same guide, same condition, "
                "different chemistry"
            )
            for row in chem["pairs"]:
                lines.append(
                    f"    {row['guide'][:18]}... {row['condition']:<10} "
                    f"{row['a']} ({row['chemistry_a']}) = {_fmt(row['value_a'])}   "
                    f"{row['b']} ({row['chemistry_b']}) = {_fmt(row['value_b'])}   "
                    f"gap = {_fmt(row['gap'])}"
                )
            lines.append(f"  {chem['verdict']}")

        if self.notes:
            lines.append("\n-- notes --")
            lines.extend(f"  * {note}" for note in self.notes)
        return "\n".join(lines)


def _fmt(value: Any) -> str:
    if value is None:
        return "n/a"
    if isinstance(value, float):
        return f"{value:.4g}"
    return str(value)


def run_sensitivity(
    dataset: LabelledDataset,
    base_config: LabelConfig | None = None,
    *,
    annotator: SeedAnnotator | None = None,
    regions: Mapping[str, str] | None = None,
    top_k: int = 20,
    condition_strategy: str = "de_count",
) -> SensitivityReport:
    """Run all four strategies on one dataset and report how far conclusions move."""
    base_config = base_config or LabelConfig()

    label_sets: dict[str, LabelSet] = {}
    summaries: dict[str, dict[str, Any]] = {}
    for name in STRATEGY_NAMES:
        config = LabelConfig(
            **{**_config_fields(base_config), "strategy": name}
        )
        try:
            strategy = build_strategy(config, annotator=annotator, regions=regions)
            label_set = strategy.label(dataset)
        except Exception as error:  # a failing strategy is reported, not hidden
            summaries[name] = {"error": f"{type(error).__name__}: {error}"}
            continue
        label_sets[name] = label_set
        summaries[name] = label_set.describe()

    unit_level = {name: _to_unit_level(ls) for name, ls in label_sets.items()}

    agreement: list[dict[str, Any]] = []
    overlaps: list[dict[str, Any]] = []
    names = [n for n in STRATEGY_NAMES if n in unit_level]
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            a, b = names[i], names[j]
            shared = sorted(set(unit_level[a]) & set(unit_level[b]))
            if not shared:
                agreement.append({"a": a, "b": b, "spearman": None, "n": 0})
                continue
            left = [unit_level[a][k] for k in shared]
            right = [unit_level[b][k] for k in shared]
            agreement.append(
                {"a": a, "b": b, "spearman": spearman(left, right), "n": len(shared)}
            )
            k = min(top_k, len(shared))
            top_a = {
                key
                for key, _ in sorted(
                    ((key, unit_level[a][key]) for key in shared),
                    key=lambda kv: (-kv[1], kv[0]),
                )[:k]
            }
            top_b = {
                key
                for key, _ in sorted(
                    ((key, unit_level[b][key]) for key in shared),
                    key=lambda kv: (-kv[1], kv[0]),
                )[:k]
            }
            inter = len(top_a & top_b)
            union = len(top_a | top_b)
            overlaps.append(
                {
                    "a": a,
                    "b": b,
                    "k": k,
                    "overlap": inter,
                    "jaccard": inter / union if union else 0.0,
                }
            )

    condition = _condition_sensitivity(unit_level.get(condition_strategy, {}), condition_strategy)
    chemistry = _chemistry_sensitivity(
        dataset, unit_level.get(condition_strategy, {}), condition_strategy
    )

    notes = list(dataset.integrity.notes)
    notes.append(
        "Spearman is computed at the (compound, condition) unit. The transcript-level "
        "strategy is summed within its unit for this comparison only -- that aggregates "
        "transcripts inside one condition and never across conditions."
    )
    return SensitivityReport(
        strategies=summaries,
        agreement=tuple(agreement),
        shortlist_overlap=tuple(overlaps),
        condition_sensitivity=condition,
        chemistry_sensitivity=chemistry,
        dataset=dataset.describe(),
        notes=tuple(notes),
    )


def _config_fields(config: LabelConfig) -> dict[str, Any]:
    return {
        "thresholds": config.thresholds,
        "expression_filter": config.expression_filter,
        "detection_power_correction": config.detection_power_correction,
        "n_expression_strata": config.n_expression_strata,
        "combine_replicates": config.combine_replicates,
        "replicate_statistic": config.replicate_statistic,
        "condition_policy": config.condition_policy,
        "restrict_cell_systems": config.restrict_cell_systems,
        "restrict_dose_band": config.restrict_dose_band,
        "condition_on_dose": config.condition_on_dose,
        "exclude_on_target": config.exclude_on_target,
        "exclude_pathway_genes": config.exclude_pathway_genes,
        "binary_source": config.binary_source,
        "binary_threshold": config.binary_threshold,
    }


def _condition_sensitivity(
    values: Mapping[tuple[str, tuple[str, ...]], float], strategy: str
) -> dict[str, Any]:
    """Compare within-compound spread across conditions to between-compound spread.

    If the within spread approaches the between spread, a single per-compound label is
    dominated by which condition it came from -- which is the measured form of §5's
    claim that averaging across conditions destroys the structure that explains the
    variation.
    """
    by_compound: dict[str, list[float]] = defaultdict(list)
    for (compound_id, _condition), value in values.items():
        by_compound[compound_id].append(value)

    multi = {c: v for c, v in by_compound.items() if len(v) > 1}
    if not multi:
        return {"n_compounds": 0, "strategy": strategy}

    ranges = sorted(max(v) - min(v) for v in multi.values())
    median_range = statistics.median(ranges)

    per_compound_mean = sorted(statistics.fmean(v) for v in by_compound.values())
    if len(per_compound_mean) >= 4:
        q1 = per_compound_mean[len(per_compound_mean) // 4]
        q3 = per_compound_mean[(3 * len(per_compound_mean)) // 4]
        between = q3 - q1
    else:
        between = max(per_compound_mean) - min(per_compound_mean)

    ratio = median_range / between if between else None
    if ratio is None:
        verdict = "between-compound spread is zero; the comparison is undefined"
    elif ratio >= 0.5:
        verdict = (
            f"VERDICT: within-compound movement across conditions is {ratio:.0%} of the "
            "between-compound spread. A single per-compound label would be substantially "
            "a statement about which condition was chosen. Keep conditions as covariates."
        )
    else:
        verdict = (
            f"VERDICT: within-compound movement across conditions is {ratio:.0%} of the "
            "between-compound spread. Conditions still matter and are kept, but they do "
            "not dominate the ranking on this dataset."
        )
    return {
        "n_compounds": len(multi),
        "strategy": strategy,
        "median_within_compound_range": median_range,
        "max_within_compound_range": ranges[-1],
        "between_compound_iqr": between,
        "ratio": ratio,
        "verdict": verdict,
    }


def _chemistry_sensitivity(
    dataset: LabelledDataset,
    values: Mapping[tuple[str, tuple[str, ...]], float],
    strategy: str,
) -> dict[str, Any]:
    """Label gap between compounds that share a guide but differ in chemistry.

    The point the Egli/Manoharan result makes, measured rather than cited: if this gap
    is large, then sequence alone is not a compound identity and any pipeline keyed on
    sequence is merging molecules that behave differently.
    """
    by_sequence: dict[str, list] = defaultdict(list)
    for record in dataset.records:
        by_sequence[record.sequence_key].append(record)

    rows: list[dict[str, Any]] = []
    for sequence, group in sorted(by_sequence.items()):
        if len(group) < 2:
            continue
        for i in range(len(group)):
            for j in range(i + 1, len(group)):
                left, right = group[i], group[j]
                if left.chemistry.key == right.chemistry.key:
                    continue
                # Same format too, so chemistry is the lone difference.
                if left.format != right.format:
                    continue
                left_units = {k for k in values if k[0] == left.compound_id}
                right_units = {k for k in values if k[0] == right.compound_id}
                shared = {k[1] for k in left_units} & {k[1] for k in right_units}
                for condition_key in sorted(shared):
                    va = values[(left.compound_id, condition_key)]
                    vb = values[(right.compound_id, condition_key)]
                    rows.append(
                        {
                            "guide": sequence,
                            "condition": condition_key[0],
                            "a": left.compound_id,
                            "chemistry_a": left.chemistry.label,
                            "value_a": va,
                            "b": right.compound_id,
                            "chemistry_b": right.chemistry.label,
                            "value_b": vb,
                            "gap": va - vb,
                        }
                    )

    if not rows:
        return {"n_pairs": 0, "strategy": strategy}

    gaps = [abs(r["gap"]) for r in rows]
    spread = [v for v in values.values()]
    between = (max(spread) - min(spread)) if spread else 0.0
    median_gap = statistics.median(gaps)
    share = median_gap / between if between else None
    verdict = (
        f"VERDICT: the median label gap between same-sequence, same-condition, "
        f"different-chemistry compounds is {median_gap:.4g}"
        + (
            f", {share:.0%} of the full label range across all units. "
            if share is not None
            else ". "
        )
        + "Chemistry is a compound identity key, not a feature to be added later: "
        "two records with one 21-mer can carry opposite labels (Egli, Schlegel & "
        "Manoharan, RNA 29(4):402-414, 2023)."
    )
    return {
        "n_pairs": len(rows),
        "strategy": strategy,
        "median_abs_gap": median_gap,
        "max_abs_gap": max(gaps),
        "label_range": between,
        "gap_as_share_of_range": share,
        "pairs": rows,
        "verdict": verdict,
    }
