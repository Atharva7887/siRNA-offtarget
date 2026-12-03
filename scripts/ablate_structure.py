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
from sirna_ot.models.feature_scorer import FeatureScorer  # noqa: E402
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
    parser.add_argument("--max-rows", type=int, default=0,
                        help="subsample rows (0 = all). Compound-complete, see below.")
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
    label_config = config.labels.model_copy(update={"strategy": args.strategy})
    annotator = SuppliedSeedAnnotator(table=supplied)
    label_set = build_strategy(label_config, annotator=annotator).label(dataset)
    instances, labels = build_instances(
        dataset, label_set, site_counts, threshold=args.threshold
    )
    print(f"  {len(instances):,} rows, {sum(labels):,} positive "
          f"({sum(labels) / len(labels):.2%})")

    if args.max_rows and len(instances) > args.max_rows:
        # Subsample by COMPOUND, never by row: dropping random rows from within a
        # compound would break the nesting the splits rely on (principle 1) and change
        # each compound's apparent burden.
        by_compound: dict[str, list[int]] = {}
        for index, instance in enumerate(instances):
            by_compound.setdefault(instance.compound_id, []).append(index)
        kept: list[int] = []
        for compound in sorted(by_compound):
            if len(kept) >= args.max_rows:
                break
            kept.extend(by_compound[compound])
        kept.sort()
        instances = [instances[i] for i in kept]
        labels = [labels[i] for i in kept]
        print(f"  subsampled to {len(instances):,} rows "
              f"({len({i.compound_id for i in instances})} whole compounds)")

    print(f"loading accessibility from {args.accessibility} ...")
    lookup = AccessibilityLookup.load(args.accessibility)
    print(f"  {lookup.describe()}")

    sequence_family = SequenceFeatures()
    structure_family = StructureFamily(lookup=lookup, utrs=utrs)
    full = FeatureSet(families=(sequence_family, structure_family))
    print(f"feature set: {full.names} -> {len(full.columns)} columns")

    control = BatchOnlyControl(
        features=tuple(config.baselines.batch_only.features)
    ).fit(instances, labels, strict=False)

    variants: dict[str, FeatureSet] = {"all": full}
    for dropped, remaining in full.ablations():
        variants[f"without_{dropped}"] = remaining
    for only, alone in full.solos():
        variants[f"only_{only}"] = alone

    scorers = [
        FeatureScorer(feature_set=fs, name=f"lin_{tag}")
        for tag, fs in variants.items()
    ]
    scorers.append(control)

    split_types = tuple(s for s in args.splits.split(",") if s)
    print(f"\nrunning {len(scorers)} scorers x {args.folds} folds x {split_types} ...")
    report = run_validation(
        scorers,
        instances,
        labels,
        split_types=split_types,
        n_folds=args.folds,
        n_resamples=args.resamples,
        recall_targets=config.baselines.recall_targets,
    )

    headline_split = split_types[0]
    print(f"\n=== AUROC, {headline_split}-disjoint (mean over folds) ===")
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
    if "all" in by_tag and "without_structure" in by_tag:
        delta = by_tag["all"]["mean"] - by_tag["without_structure"]["mean"]
        print(f"\n  structure contributes: {delta:+.4f} AUROC "
              f"(all - without_structure)")

    print(f"\n=== retention at 20% recall, {headline_split}-disjoint ===")
    for tag in list(variants) + ["batch_only"]:
        name = control.name if tag == "batch_only" else f"lin_{tag}"
        stats = summarise(report, name, "retention_at_recall_0.20", headline_split)
        if stats:
            print(f"  {tag:24} keep {stats['mean']:.2%} "
                  f"-> {1 / stats['mean']:.1f}x reduction")

    print("\n=== power ===")
    print("  " + report.power["message"])

    payload = report.to_dict()
    payload["ablation"] = {
        "variants": sorted(variants),
        "structure_delta_auroc": delta,
        "headline_split": headline_split,
        "label_strategy": args.strategy,
        "n_rows": len(instances),
        "n_positive": sum(labels),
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
