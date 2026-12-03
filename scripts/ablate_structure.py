"""Ablation: what does target accessibility actually buy? (§6.1)

The question this answers is a commercial one as much as a scientific one. ViennaRNA is
research-only under §5.1, so if accessibility adds little we drop it and the licence
question disappears; if it adds a lot, the EternaFold swap becomes worth real effort.
Nobody can decide that without a number.

Method
------
Everything runs through the §6.3 harness, so every figure carries a cluster-bootstrap CI
and a stated split type, and the batch-only control is present by construction. Models
are **refitted inside every fold** (`FeatureScorer.refit`), so the ablation compares
like with like and no test row contributes to its own scaler.

Reported for each feature set:

* **leave-one-out** -- the set minus one family. Understates a family that is redundant
  with another.
* **family-alone** -- that family by itself. Understates a family that only works in
  combination.

Reporting both is how those two cases become distinguishable; §6.1 asks for exactly that.

Usage:
    python scripts/ablate_structure.py --accessibility data/work/accessibility.tsv
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from sirna_ot.baselines.batch_only import BatchOnlyControl  # noqa: E402
from sirna_ot.canonical import canonical_json, write_text_atomic  # noqa: E402
from sirna_ot.config import load_config  # noqa: E402
from sirna_ot.enumerate.readout_sites import (  # noqa: E402
    enumerate_readout_sites,
    load_utr_fasta,
)
from sirna_ot.features.accessibility import AccessibilityLookup  # noqa: E402
from sirna_ot.features.base import FeatureSet  # noqa: E402
from sirna_ot.features.sequence import SequenceFeatures  # noqa: E402
from sirna_ot.features.structure import StructureFamily  # noqa: E402
from sirna_ot.labels import SuppliedSeedAnnotator, build_strategy  # noqa: E402
from sirna_ot.labels.benchmark import build_instances  # noqa: E402
from sirna_ot.labels.deeprnai import load as load_deeprnai  # noqa: E402
from sirna_ot.models.feature_scorer import (  # noqa: E402
    PrecomputedFeatures,
    PrecomputedScorer,
)
from sirna_ot.refdata.fetch import species_cache_dir  # noqa: E402
from sirna_ot.validation.harness import run_validation  # noqa: E402


def summarise(report, scorer_name: str, metric: str, split_type: str):
    """Mean point estimate and CI width across folds, for one scorer/metric/split."""
    chosen = [
        m
        for m in report.headline
        if m.scorer == scorer_name
        and m.name == metric
        and m.split_type == split_type
        and m.interval.point is not None
    ]
    if not chosen:
        return None
    points = [m.interval.point for m in chosen]
    lows = [m.interval.low for m in chosen if m.interval.low is not None]
    highs = [m.interval.high for m in chosen if m.interval.high is not None]
    return {
        "mean": sum(points) / len(points),
        "ci_low": sum(lows) / len(lows) if lows else None,
        "ci_high": sum(highs) / len(highs) if highs else None,
        "n_folds": len(points),
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--dataset", default="data/raw/deeprnai/deeprnai_dataset.csv.gz")
    parser.add_argument("--accessibility", default="data/work/accessibility.tsv")
    parser.add_argument("--species", default="human_refseq")
    parser.add_argument("--mode", default="public")
    parser.add_argument("--strategy", default="transcript_level")
    parser.add_argument("--threshold", type=float, default=None)
    parser.add_argument("--folds", type=int, default=4)
    parser.add_argument("--resamples", type=int, default=300)
    parser.add_argument("--splits", default="project,compound")
    # The reachable range, not 90%. docs/recall_ceiling.md puts the
    # hybridisation ceiling near 34%, so retention at 90% recall is ~1x.
    parser.add_argument("--recall-targets", default="0.10,0.20,0.33,0.50")
    # 112 sequence columns x 1.8M rows is ~216M Python floats, several GB as tuples.
    # The ablation needs enough rows and every project represented, not every row.
    parser.add_argument("--max-rows", type=int, default=250_000,
                        help="subsample to about N rows, whole compounds, stratified "
                             "across projects. 0 = use all rows (memory-hungry).")
    parser.add_argument("--out", default="reports/ablation_structure.json")
    args = parser.parse_args()

    started = time.time()
    # Declaring viennarna is what makes the run lawful AND what records in the
    # provenance that these results are research-only (§5.1).
    config = load_config(
        args.mode,
        overrides={"compliance": {"research_only_enabled": ["viennarna"]}},
    )

    print("loading DeepRNAi ...")
    dataset, supplied = load_deeprnai(args.dataset)
    guides = sorted({r.guide.upper() for r in dataset.records})
    transcripts = sorted({m.transcript_id for m in dataset.measurements})

    key, ref = config.species(args.species)
    utrs = load_utr_fasta(
        species_cache_dir(Path(config.paths.cache_dir), key, ref)
        / "derived"
        / "three_prime_utr.fa"
    )

    print("enumerating seed sites ...")
    sites = enumerate_readout_sites(guides, utrs, transcripts=transcripts)
    site_counts = {
        (guide, tid): tally
        for guide, per in sites.counts.items()
        for tid, tally in per.items()
    }

    print(f"building labels (strategy={args.strategy}) ...")
    # config.labels is the pydantic block; the labels package wants its dataclass form.
    # to_label_config() is the bridge, and the strategy override is dataclasses.replace
    # -- the same path cmd_score takes, so the two cannot drift.
    from dataclasses import replace as _replace

    label_config = _replace(config.labels.to_label_config(), strategy=args.strategy)
    annotator = SuppliedSeedAnnotator(table=supplied)
    label_set = build_strategy(label_config, annotator=annotator).label(dataset)
    instances, labels = build_instances(
        dataset, label_set, site_counts, threshold=args.threshold
    )
    print(f"  {len(instances):,} rows, {sum(labels):,} positive "
          f"({sum(labels) / len(labels):.2%})")

    if args.max_rows and len(instances) > args.max_rows:
        # Subsample by COMPOUND, never by row. Dropping random rows from within a
        # compound would break the nesting the splits rely on (principle 1) and change
        # each compound's apparent off-target burden.
        #
        # Stratified across projects, round-robin: taking compounds in sorted order
        # would load the sample onto whichever projects sort first, and a
        # project-disjoint split needs every project represented or there is nothing
        # to hold out.
        by_compound: dict[str, list[int]] = {}
        project_of: dict[str, str | None] = {}
        for index, instance in enumerate(instances):
            by_compound.setdefault(instance.compound_id, []).append(index)
            project_of[instance.compound_id] = instance.project_id
        by_project: dict[str, list[str]] = {}
        for compound in sorted(by_compound):
            by_project.setdefault(project_of[compound] or "<none>", []).append(compound)

        kept: list[int] = []
        exhausted = False
        position = 0
        while not exhausted and len(kept) < args.max_rows:
            exhausted = True
            for project in sorted(by_project):
                compounds = by_project[project]
                if position < len(compounds):
                    exhausted = False
                    kept.extend(by_compound[compounds[position]])
                    if len(kept) >= args.max_rows:
                        break
            position += 1
        kept.sort()
        instances = [instances[i] for i in kept]
        labels = [labels[i] for i in kept]
        print(f"  subsampled to {len(instances):,} rows "
              f"({len({i.compound_id for i in instances})} whole compounds)")

    print(f"loading accessibility from {args.accessibility} ...")
    lookup = AccessibilityLookup.load(args.accessibility)
    print(f"  {lookup.describe()}")

    # THREE families, not two. The first run put site presence and accessibility in one
    # "structure" family, and `struct_present` -- a seed-site indicator -- carried the
    # largest weight by far. That made the ablation credit openness with the seed's
    # work, when the seed signal was already measured independently at RR 2.85.
    # Splitting them is what makes `without_accessibility` vs `all` answer the actual
    # hypothesis: does openness add anything CONDITIONAL on a site being there?
    sequence_family = SequenceFeatures()
    presence_family = StructureFamily(
        lookup=lookup, utrs=utrs, group="presence", name="site_presence"
    )
    accessibility_family = StructureFamily(
        lookup=lookup, utrs=utrs, group="accessibility", name="accessibility"
    )
    full = FeatureSet(
        families=(sequence_family, presence_family, accessibility_family)
    )
    print(f"feature set: {full.names} -> {len(full.columns)} columns")

    control = BatchOnlyControl(
        features=tuple(config.baselines.batch_only.features)
    ).fit(instances, labels, strict=False)

    # Leave-one-out and family-alone coincide whenever there are exactly two families:
    # dropping A leaves B, which is also "B alone". Fitting both would train the same
    # model twice and print it under two names, which reads as corroboration when it is
    # the same number. Deduplicate on the column set, keeping the first (clearer) name.
    variants: dict[str, FeatureSet] = {"all": full}
    for dropped, remaining in full.ablations():
        variants[f"without_{dropped}"] = remaining
    for only, alone in full.solos():
        variants[f"only_{only}"] = alone

    seen: dict[tuple[str, ...], str] = {}
    deduped: dict[str, FeatureSet] = {}
    aliases: dict[str, str] = {}
    for tag, feature_set in variants.items():
        key = feature_set.columns
        if key in seen:
            aliases[tag] = seen[key]
            continue
        seen[key] = tag
        deduped[tag] = feature_set
    variants = deduped
    if aliases:
        print("  identical feature sets collapsed: "
              + ", ".join(f"{a} == {b}" for a, b in sorted(aliases.items())))

    print("precomputing the feature matrix ...")
    t_pre = time.time()
    precomputed = PrecomputedFeatures.build(full, instances)
    print(f"  {precomputed.matrix.shape[0]:,} x "
          f"{precomputed.matrix.shape[1]} [{time.time() - t_pre:.1f}s]")

    scorers = [
        PrecomputedScorer(
            precomputed=precomputed, columns=fs.columns, name=f"lin_{tag}"
        )
        for tag, fs in variants.items()
    ]
    scorers.append(control)

    split_types = tuple(s for s in args.splits.split(",") if s)
    recall_targets = tuple(float(x) for x in args.recall_targets.split(",") if x)
    print(f"\nrunning {len(scorers)} scorers x {args.folds} folds x {split_types} ...")
    report = run_validation(
        scorers,
        instances,
        labels,
        split_types=split_types,
        n_folds=args.folds,
        n_resamples=args.resamples,
        recall_targets=recall_targets,
    )

    headline_split = split_types[0]
    print(f"\n=== AUROC, {headline_split}-disjoint (per-fold mean; bracket = mean of per-fold CI bounds, NOT pooled) ===")
    rows = []
    for tag in list(variants) + ["batch_only"]:
        name = control.name if tag == "batch_only" else f"lin_{tag}"
        stats = summarise(report, name, "auroc", headline_split)
        if stats is None:
            print(f"  {tag:24} (no CI available)")
            continue
        rows.append((tag, stats))
        print(f"  {tag:24} {stats['mean']:.4f} "
              f"[{stats['ci_low']:.4f}, {stats['ci_high']:.4f}]")

    by_tag = dict(rows)
    delta = None
    if "all" in by_tag and "without_accessibility" in by_tag:
        delta = by_tag["all"]["mean"] - by_tag["without_accessibility"]["mean"]
        print(f"\n  ACCESSIBILITY contributes: {delta:+.4f} AUROC "
              f"(all - without_accessibility)")
        print("  i.e. what openness adds on top of seed presence and sequence --")
        print("  which is the hypothesis, as distinct from re-measuring the seed.")
        # A per-fold spread is the only honest yardstick here: the bracket above is the
        # mean of per-fold CI bounds, not a pooled interval, so it cannot be read as a
        # significance test on the delta.
        spread = by_tag["all"]["ci_high"] - by_tag["all"]["ci_low"]
        if abs(delta) < spread:
            print(f"  -> smaller than the within-fold CI width ({spread:.4f}). "
                  "Not distinguishable from zero at this sample size.")

    for target in recall_targets:
        print(
            f"\n=== retention at {target:.0%} recall, "
            f"{headline_split}-disjoint ==="
        )
        for tag in list(variants) + ["batch_only"]:
            name = control.name if tag == "batch_only" else f"lin_{tag}"
            stats = summarise(
                report, name, f"retention_at_recall_{target:.2f}", headline_split
            )
            if stats and stats["mean"] > 0:
                print(f"  {tag:24} keep {stats['mean']:.2%} "
                      f"-> {1 / stats['mean']:.1f}x reduction")

    print("\n=== power ===")
    print("  " + report.power["message"])

    # Direction matters as much as magnitude: the mechanistic hypothesis predicts
    # that MORE accessible sites repress MORE, i.e. a positive coefficient on
    # accessibility. A strong negative would mean the feature is working, but not
    # for the reason claimed -- worth seeing rather than inferring from AUROC.
    # `report.scorers` describes the scorers the harness was HANDED, which are unfitted
    # -- it refits a fresh copy inside each fold and those are discarded. So fit one
    # explicitly here purely to read the weights. This is NOT a validation number: it
    # is fitted on everything and is only used to see the sign of the accessibility
    # terms.
    inspection = next(
        (s for s in scorers if getattr(s, "name", "") == "lin_all"), None
    )
    if inspection is not None:
        struct = {
            name: value
            for name, value in inspection.refit(instances, labels)
            .describe()
            .get("coefficients", {})
            .items()
            if name.startswith("struct_")
        }
        if struct:
            print("\n=== structure coefficients (fitted on ALL rows, for sign only) ===")
            print("  the hypothesis predicts a POSITIVE weight on accessibility:")
            for name, value in sorted(struct.items(), key=lambda kv: -abs(kv[1])):
                print(f"  {name:26} {value:+.5f}")
            payload_struct = struct
        else:
            payload_struct = {}
    else:
        payload_struct = {}

    payload = report.to_dict()
    payload["ablation"] = {
        "variants": sorted(variants),
        "structure_delta_auroc": delta,
        "headline_split": headline_split,
        "label_strategy": args.strategy,
        "n_rows": len(instances),
        "n_positive": sum(labels),
        "structure_coefficients_all_rows": payload_struct,
        "ci_note": (
            "AUROC brackets in the console are the mean of per-fold CI bounds, not a "
            "pooled interval. Per-fold intervals are in report['headline']."
        ),
    }
    payload["clearance"] = {
        "research_only_enabled": list(config.compliance.research_only_enabled),
        "warning": (
            "accessibility features derive from ViennaRNA RNAplfold (research-only). "
            "Any model fitted on them inherits that restriction and must be re-derived "
            "with a cleared engine before a deliverable."
        ),
    }
    out = Path(args.out)
    write_text_atomic(out, canonical_json(payload))
    print(f"\nwrote {out}")
    print(f"elapsed: {time.time() - started:.1f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
