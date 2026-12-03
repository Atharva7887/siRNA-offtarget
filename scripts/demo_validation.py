"""Demonstrate the §6.3 harness on a synthetic set with KNOWN structure.

No labels exist yet, so this cannot measure biology. What it *can* do is verify that the
harness detects structure we deliberately planted -- which is the only way to trust it
before real data arrives.

Planted, with the ground truth known by construction:

1. **A real seed-driven signal.** Probability of a transcript falling rises with its
   weighted seed-site count. POTS should find this.
2. **A project-level confound.** Each project has an offset applied to every one of its
   compounds. A project-disjoint split must survive it; a random-row split will exploit
   it and report a better number. That gap is leakage, and the harness should show it.
3. **A batch effect.** Plates differ in baseline hit rate. The batch-only control should
   find this and nothing else.

Usage:
    python scripts/demo_validation.py
"""

from __future__ import annotations

import random
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from sirna_ot.baselines.base import Instance  # noqa: E402
from sirna_ot.baselines.batch_only import BatchOnlyControl, interpret  # noqa: E402
from sirna_ot.baselines.sidirect import SeedTmRule  # noqa: E402
from sirna_ot.baselines.sispotr import PotsRule, pots_score  # noqa: E402
from sirna_ot.canonical import canonical_json, write_text_atomic  # noqa: E402
from sirna_ot.config import load_config  # noqa: E402
from sirna_ot.models import power  # noqa: E402
from sirna_ot.validation.harness import run_validation  # noqa: E402

SEED = 1734
N_PROJECTS = 12
COMPOUNDS_PER_PROJECT = 4
TRANSCRIPTS_PER_COMPOUND = 60
BATCHES = ("plate1", "plate2", "plate3")
TAIL = "GCATCTGACTGTA"


def build_dataset() -> tuple[list[Instance], list[int]]:
    rng = random.Random(SEED)
    instances: list[Instance] = []
    labels: list[int] = []

    for p in range(N_PROJECTS):
        # (2) Project-level confound: a per-project shift every compound inherits.
        project_offset = rng.uniform(-0.25, 0.25)
        for c in range(COMPOUNDS_PER_PROJECT):
            compound = f"P{p:02d}-C{c}"
            seed_seq = "".join(rng.choice("ACGT") for _ in range(7))
            guide = "A" + seed_seq + TAIL
            batch = BATCHES[(p + c) % len(BATCHES)]
            # (3) Batch effect: plates differ in baseline hit rate.
            batch_offset = {"plate1": 0.10, "plate2": 0.0, "plate3": -0.10}[batch]

            for t in range(TRANSCRIPTS_PER_COMPOUND):
                counts = {
                    "8mer": rng.choice([0, 0, 0, 1]),
                    "7mer-m8": rng.choice([0, 0, 1, 2]),
                    "7mer-A1": rng.choice([0, 0, 1]),
                    "6mer": rng.randint(0, 6),
                }
                # (1) Real signal: probability rises with weighted site count.
                strength = pots_score(counts) / 60.0
                probability = min(
                    0.95,
                    max(0.02, 0.15 + 0.5 * strength + project_offset + batch_offset),
                )
                label = 1 if rng.random() < probability else 0

                instances.append(
                    Instance(
                        compound_id=compound,
                        transcript_id=f"{compound}-T{t:03d}",
                        guide=guide,
                        project_id=f"P{p:02d}",
                        site_counts=counts,
                        mismatch_positions=(3, 11) if t % 3 else None,
                        context={
                            "experiment": f"E{p // 3}",
                            "batch": batch,
                            "cell_system": "HeLa",
                            "dose_band": "low" if t % 2 else "high",
                            "timepoint": "24h",
                            "platform": "rnaseq",
                        },
                    )
                )
                labels.append(label)
    return instances, labels


def main() -> int:
    config = load_config("public")
    instances, labels = build_dataset()

    print(f"{len(instances):,} rows | "
          f"{len({i.project_id for i in instances})} projects | "
          f"{len({i.compound_id for i in instances})} compounds | "
          f"positive rate {sum(labels) / len(labels):.1%}\n")

    # The control is fitted on everything here only because this is a demonstration of
    # the harness. In a real run it is fitted inside each fold, on training data alone.
    control = BatchOnlyControl(
        features=tuple(config.baselines.batch_only.features)
    ).fit(instances, labels, strict=True)

    report = run_validation(
        [SeedTmRule(), PotsRule(), control],
        instances,
        labels,
        n_folds=4,
        recall_targets=config.baselines.recall_targets,
        n_resamples=400,
        seed=SEED,
    )

    print(report.render())

    print("\n=== control comparison ===")
    control_metrics = [
        m for m in report.headline
        if m.scorer == control.name and m.name == "auroc" and m.split_type == "project"
    ]
    if control_metrics:
        floor = sum(m.interval.point for m in control_metrics) / len(control_metrics)
        for name in ("sispotr_pots", "sidirect_seed_tm"):
            theirs = [
                m for m in report.headline
                if m.scorer == name and m.name == "auroc" and m.split_type == "project"
            ]
            if theirs:
                value = sum(m.interval.point for m in theirs) / len(theirs)
                print("  " + interpret(
                    {"scorer": control.name, "auroc": floor},
                    {"scorer": name, "auroc": value},
                ))

    print("\n=== power, for the record ===")
    for n in (20, 30, 41, 48):
        print(f"  {n:>3} held-out compounds -> "
              f"{power.power_for_correlation(n, 0.45):.0%} power at rho=0.45")

    out = Path(config.paths.reports_dir) / "demo_validation.json"
    write_text_atomic(out, canonical_json(report.to_dict()))
    print(f"\nwrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
