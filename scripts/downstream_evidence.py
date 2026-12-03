"""Is the unexplained residual the downstream consequence of the intended knockdown?

`docs/recall_ceiling.md` established that only ~34% of measured down-calls are
attributable to hybridisation evidence we can compute. The leading hypothesis for the
other ~66% is that it is (a) the secondary consequence of the *intended* target falling,
and (b) cytotoxicity. This script tests (a).

Why within-dataset, and not a CRISPRi reference
-----------------------------------------------
The obvious route is a public genome-scale CRISPRi Perturb-seq signature for each target
gene. That carries a transfer problem: CRISPRi silences transcriptionally in the nucleus,
RNAi cleaves mRNA in the cytoplasm, and the reference would come from another lab's assay
and cell panel.

DeepRNAi already contains the experiment. Many guides share a target gene (EIF1AX 84,
EDEM2 54, NCL 44 ...), and **guides against one target have different seeds** — so they
differ in off-target profile while sharing the on-target consequence. A transcript that
falls consistently across many different guides against gene G is therefore a candidate
downstream consequence of G, measured in the right cells, in the right assay.

The circularity, and how it is handled
--------------------------------------
The evidence is derived from the same measurements that supply the outcome, so it must be
constructed **leave-one-guide-out**: for compound `c`, the downstream set is built from the
*other* compounds against the same target, never from `c` itself.

That breaks the direct circularity but not a second confound: guides against one target all
sit in one project, so "shared across same-target guides" could be batch structure rather
than biology. Hence the matched control below.

The control that decides it
---------------------------
`different_target` repeats the identical construction using a count-matched set of guides
against a *different* gene. That absorbs exactly what a generic signature would produce —
ribosomal, proteostasis and stress genes move under almost any perturbation, and the
unexplained down-calls are enriched in precisely those. If `same_target` does not clearly
exceed `different_target`, we have explained nothing and should say so.

Output is a population rate (risk ratio → attributable fraction), never a per-transcript
relabelling. The label is untouched, so every harness claim stays as honest as it is today.
"""

from __future__ import annotations

import argparse
import json
import pickle
import random
import sys
from collections import defaultdict
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "src"))

from sirna_ot.canonical import canonical_json, write_text_atomic  # noqa: E402
from sirna_ot.labels.attributable import attributable_fraction  # noqa: E402
from sirna_ot.labels.de import DeThresholds, ExpressionStrata  # noqa: E402
from sirna_ot.labels.deeprnai import load as load_deeprnai  # noqa: E402


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--deeprnai", default="data/raw/deeprnai/deeprnai_dataset.csv.gz"
    )
    parser.add_argument("--seed-sites", default="data/work/deeprnai_readout_sites.pkl")
    parser.add_argument("--near-match", default="data/work/deeprnai_nearmatch.pkl")
    parser.add_argument(
        "--support",
        type=float,
        default=0.5,
        help="a transcript is 'downstream' if down in >= this fraction of the other "
        "guides against the same target (default 0.5)",
    )
    parser.add_argument(
        "--min-other",
        type=int,
        default=4,
        help="skip a compound whose target has fewer than this many OTHER guides in "
        "the same cell line; below it the fraction is too noisy to mean anything",
    )
    parser.add_argument(
        "--mode",
        choices=["vote", "mean_lfc"],
        default="vote",
        help="vote: transcript must independently clear FC+FDR in >= --support of the "
        "other guides. mean_lfc: use the MEAN log2FC across the other guides, which "
        "detects consistent small shifts that no single guide calls significant -- "
        "and downstream effects are usually subtler than direct silencing.",
    )
    parser.add_argument(
        "--mean-lfc-threshold",
        type=float,
        default=-0.1,
        help="mean_lfc mode: a transcript is 'downstream' when its mean log2FC across "
        "the other guides is at or below this (default -0.1)",
    )
    parser.add_argument("--bootstrap", type=int, default=100)
    parser.add_argument("--seed", type=int, default=1734)
    parser.add_argument("--out", default="reports/downstream_evidence.json")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    thresholds = DeThresholds()

    print("loading DeepRNAi ...", flush=True)
    dataset, _ = load_deeprnai(args.deeprnai)
    dataset = dataset.combine_replicates()
    records = dataset.by_compound
    print(f"  {len(dataset.measurements):,} measurements")

    # -- hybridisation evidence, so we can isolate the residual -----------------
    # These two pickles are artefacts THIS repo wrote (the seed route and the bowtie2
    # near-match route over the DeepRNAi readouts); they are not third-party input, so
    # unpickling them is not a trust boundary. Pickle is still the wrong long-term
    # format here for a different reason: it is version-fragile and not byte-stable
    # across interpreters, which sits badly with principle 4. They are a local cache of
    # a 27 s and a 93 s computation, both reproducible from source, so nothing is lost
    # by regenerating them -- but if these ever become shared artefacts they should move
    # to TSV/Parquet like `accessibility.tsv` did.
    print("loading cached enumeration ...", flush=True)
    with open(args.seed_sites, "rb") as handle:
        sites = pickle.load(handle)
    with open(args.near_match, "rb") as handle:
        near = pickle.load(handle)
    seed_by_guide = {g: set(d) for g, d in sites.counts.items()}
    nm_by_guide: dict[str, set[str]] = defaultdict(set)
    for candidate in near:
        nm_by_guide[candidate.query_id].add(candidate.transcript_id)

    def has_hybridisation(compound_id: str, transcript_id: str) -> bool:
        guide = records[compound_id].guide.upper()
        return (
            transcript_id in seed_by_guide.get(guide, ())
            or transcript_id in nm_by_guide.get(guide, ())
        )

    # -- down-call table, keyed for the leave-one-out construction --------------
    print("building the down-call table ...", flush=True)
    # (cell, target) -> compound -> {transcript: down}
    # transcript -> (called down, log2fc). `vote` reads the first, `mean_lfc` the second.
    by_group: dict[tuple[str, str], dict[str, dict[str, tuple[bool, float]]]] = (
        defaultdict(lambda: defaultdict(dict))
    )
    on_target_lfc: dict[str, float] = {}
    for m in dataset.measurements:
        if m.is_on_target:
            # Per-compound on-target knockdown, for the dose-response check below.
            on_target_lfc[m.compound_id] = m.log2fc
            continue
        record = records[m.compound_id]
        key = (m.condition.cell_system, record.target_gene or "?")
        by_group[key][m.compound_id][m.transcript_id] = (thresholds.calls(m), m.log2fc)

    rng = random.Random(args.seed)
    cells = sorted({cell for cell, _ in by_group})
    targets_by_cell: dict[str, list[str]] = defaultdict(list)
    for cell, target in sorted(by_group):
        targets_by_cell[cell].append(target)

    def downstream_set(
        pool: list[dict[str, tuple[bool, float]]], support: float
    ) -> set[str]:
        """Transcripts the supplied guides agree are down.

        `vote` counts independent FC+FDR calls; `mean_lfc` averages the effect size.
        The second exists because a downstream consequence is usually a small shift
        shared by every guide against the target, which the first discards -- each
        guide has to clear significance alone, and a subtle effect never does.
        """
        if not pool:
            return set()
        if args.mode == "vote":
            tally: dict[str, int] = defaultdict(int)
            for calls in pool:
                for transcript_id, (down, _lfc) in calls.items():
                    if down:
                        tally[transcript_id] += 1
            need = support * len(pool)
            return {t for t, n in tally.items() if n >= need}

        totals: dict[str, float] = defaultdict(float)
        counts: dict[str, int] = defaultdict(int)
        for calls in pool:
            for transcript_id, (_down, lfc) in calls.items():
                totals[transcript_id] += lfc
                counts[transcript_id] += 1
        return {
            t
            for t, total in totals.items()
            if counts[t] and (total / counts[t]) <= args.mean_lfc_threshold
        }

    print("constructing leave-one-guide-out evidence ...", flush=True)
    same_evidence: dict[tuple[str, str], bool] = {}
    same_sets: dict[str, set[str]] = {}
    diff_evidence: dict[tuple[str, str], bool] = {}
    skipped = 0
    used_compounds = 0

    for (cell, target), compounds in sorted(by_group.items()):
        others_pool = sorted(compounds)
        # the different-target pool for this cell, flattened by compound
        other_targets = [t for t in targets_by_cell[cell] if t != target]
        diff_compounds: list[tuple[str, str]] = []
        for t in other_targets:
            for c in sorted(by_group[(cell, t)]):
                diff_compounds.append((t, c))

        for compound_id in others_pool:
            peers = [c for c in others_pool if c != compound_id]
            if len(peers) < args.min_other:
                skipped += 1
                continue
            used_compounds += 1

            same_set = downstream_set(
                [compounds[c] for c in peers], args.support
            )
            # Count-matched control: the same number of guides, drawn from other
            # targets in the same cell line, with a fixed seed so the run repeats.
            if len(diff_compounds) >= len(peers):
                drawn = rng.sample(diff_compounds, len(peers))
            else:
                drawn = diff_compounds
            diff_set = downstream_set(
                [by_group[(cell, t)][c] for t, c in drawn], args.support
            )

            same_sets[compound_id] = same_set
            for transcript_id in compounds[compound_id]:
                key = (compound_id, transcript_id)
                same_evidence[key] = transcript_id in same_set
                diff_evidence[key] = transcript_id in diff_set

    print(
        f"  {used_compounds} compound(s) usable, {skipped} skipped "
        f"(target had < {args.min_other} other guides in that cell line)"
    )
    if not used_compounds:
        print("nothing to test")
        return 1

    # -- evaluate ---------------------------------------------------------------
    scored = [
        m
        for m in dataset.measurements
        if not m.is_on_target and (m.compound_id, m.transcript_id) in same_evidence
    ]
    residual = [
        m for m in scored if not has_hybridisation(m.compound_id, m.transcript_id)
    ]
    print(
        f"  {len(scored):,} scored rows; {len(residual):,} of them carry NO "
        f"hybridisation evidence (the residual)"
    )

    strata = ExpressionStrata.fit(scored, 10)
    payload: dict[str, object] = {
        "parameters": {
            "mode": args.mode,
            "mean_lfc_threshold": args.mean_lfc_threshold,
            "support": args.support,
            "min_other": args.min_other,
            "bootstrap": args.bootstrap,
            "seed": args.seed,
            "thresholds": thresholds.describe(),
        },
        "n_compounds_used": used_compounds,
        "n_compounds_skipped": skipped,
        "n_rows_scored": len(scored),
        "n_rows_residual": len(residual),
    }

    for set_name, rows in (("all_rows", scored), ("residual_only", residual)):
        if not rows:
            continue
        print(f"\n=== {set_name} ({len(rows):,} rows) ===")
        block = {}
        for arm, evidence in (
            ("same_target (downstream hypothesis)", same_evidence),
            ("different_target (matched control)", diff_evidence),
        ):
            result = attributable_fraction(
                rows,
                evidence,
                thresholds,
                evidence_name=arm,
                strata=strata,
                n_bootstrap=args.bootstrap,
                seed=args.seed,
            )
            print("  " + result.render())
            print(
                f"      exposed {result.n_exposed:,} ({100 * result.n_exposed / result.n_rows:.1f}%)"
                f"   down|exposed {100 * result.rate_exposed:.3f}%"
                f"   down|unexposed {100 * result.rate_unexposed:.3f}%"
            )
            block[arm] = result.describe()
        payload[set_name] = block

    # -- does it scale with on-target knockdown? ------------------------------
    # The confound this answers: in DeepRNAi `project_id` IS the target gene, so
    # "shared across same-target guides" is identical to "shared across same-project
    # guides", and project-level batch is an alternative explanation the different-target
    # control cannot rule out -- that control sits in OTHER projects by construction.
    #
    # Comparing WITHIN a target holds project and batch fixed. A genuine downstream
    # consequence should be stronger in a compound that actually knocked its target down;
    # a batch artefact has no reason to care. On-target knockdown ranges from -3.97 to
    # +1.61 here, so there is real contrast to exploit.
    print()
    print("=== does the signature scale with on-target knockdown? ===")
    residual_by_compound: dict[str, list] = defaultdict(list)
    for m in residual:
        residual_by_compound[m.compound_id].append(m)

    rows_dr: list[tuple[str, float, float, int]] = []
    for compound_id, rows in sorted(residual_by_compound.items()):
        lfc = on_target_lfc.get(compound_id)
        if lfc is None or compound_id not in same_sets:
            continue
        downs = [m for m in rows if thresholds.calls(m)]
        if len(downs) < 10:
            continue
        in_set = sum(1 for m in downs if m.transcript_id in same_sets[compound_id])
        rows_dr.append(
            (records[compound_id].target_gene or "?", lfc, in_set / len(downs), len(downs))
        )

    def rankcorr(xs, ys):
        n = len(xs)
        if n < 4:
            return None
        def ranks(v):
            order = sorted(range(n), key=lambda i: v[i])
            r = [0.0] * n
            i = 0
            while i < n:
                j = i
                while j + 1 < n and v[order[j + 1]] == v[order[i]]:
                    j += 1
                avg = (i + j) / 2.0 + 1.0
                for k in range(i, j + 1):
                    r[order[k]] = avg
                i = j + 1
            return r
        rx, ry = ranks(xs), ranks(ys)
        mx, my = sum(rx) / n, sum(ry) / n
        num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
        den = (sum((a - mx) ** 2 for a in rx) ** 0.5) * (sum((b - my) ** 2 for b in ry) ** 0.5)
        return (num / den) if den else None

    dose_block: dict[str, object] = {"n_compounds": len(rows_dr)}
    print(f"  {len(rows_dr)} compound(s) with >=10 residual down-calls and an on-target measurement")
    print("  prediction: BETTER knockdown (more negative log2FC) -> HIGHER share, i.e. NEGATIVE rho")
    per_target = {}
    for target in sorted({t for t, _, _, _ in rows_dr}):
        sub = [(l, sh) for t, l, sh, _ in rows_dr if t == target]
        if len(sub) < 5:
            continue
        rho = rankcorr([a for a, _ in sub], [b for _, b in sub])
        per_target[target] = {"n": len(sub), "spearman": rho}
        print(f"    {target:<10} n={len(sub):>3}  rho = {('n/a' if rho is None else f'{rho:+.3f}')}")
    pooled = rankcorr([l for _, l, _, _ in rows_dr], [sh for _, _, sh, _ in rows_dr])
    print(f"  pooled (target NOT held fixed, shown for reference only): rho = "
          f"{('n/a' if pooled is None else f'{pooled:+.3f}')}")
    dose_block["per_target_spearman"] = per_target
    dose_block["pooled_spearman"] = pooled
    dose_block["interpretation"] = (
        "Within a target gene, project and batch are held fixed. A negative rho means "
        "compounds that knocked their target down harder carry more of the shared "
        "downstream signature, which batch structure cannot explain. A rho near zero "
        "means the excess over the different-target control is not demonstrably "
        "biological in this dataset."
    )
    payload["on_target_dose_response"] = dose_block

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    write_text_atomic(out, canonical_json(payload))
    print(f"\nwrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
