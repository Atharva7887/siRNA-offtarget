"""Fold the DeepRNAi readout 3' UTRs once and cache seed-site accessibility.

Accessibility is a property of the transcript, not of the guide: the guide only decides
*which* positions matter. So this folds each readout UTR once, samples the positions the
guides' seed sites actually need, and discards the rest -- keeping full profiles for
9,189 UTRs would be hundreds of MB of values almost none of which are ever read.

RESEARCH-ONLY: uses ViennaRNA RNAplfold. Requires
`compliance.research_only_enabled: [viennarna]`, which the engine enforces.

Usage:
    python scripts/precompute_accessibility.py --out data/work/accessibility.tsv
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from sirna_ot.config import load_config  # noqa: E402
from sirna_ot.enumerate.readout_sites import load_utr_fasta  # noqa: E402
from sirna_ot.features.accessibility import RNAplfoldEngine  # noqa: E402
from sirna_ot.features.structure import build_lookup  # noqa: E402
from sirna_ot.labels.deeprnai import load as load_deeprnai  # noqa: E402
from sirna_ot.refdata.fetch import species_cache_dir  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--dataset", default="data/raw/deeprnai/deeprnai_dataset.csv.gz")
    parser.add_argument("--species", default="human_refseq")
    parser.add_argument("--mode", default="public")
    parser.add_argument("--out", default="data/work/accessibility.tsv")
    parser.add_argument("--batch-size", type=int, default=150)
    parser.add_argument(
        "--limit-transcripts",
        type=int,
        default=0,
        help="fold only the first N transcripts (smoke test)",
    )
    args = parser.parse_args()

    config = load_config(
        args.mode,
        overrides={"compliance": {"research_only_enabled": ["viennarna"]}},
    )

    started = time.time()
    print("loading DeepRNAi ...")
    dataset, _ = load_deeprnai(args.dataset)
    guides = sorted({record.guide.upper() for record in dataset.records})
    transcripts = sorted({m.transcript_id for m in dataset.measurements})
    print(f"  {len(guides)} guides, {len(transcripts):,} readout transcripts")

    key, ref = config.species(args.species)
    utr_path = (
        species_cache_dir(Path(config.paths.cache_dir), key, ref)
        / "derived"
        / "three_prime_utr.fa"
    )
    print(f"loading 3' UTRs from {utr_path.parent.parent.name} ...")
    utrs = load_utr_fasta(utr_path)

    selected = [t for t in transcripts if t in utrs]
    if args.limit_transcripts:
        selected = selected[: args.limit_transcripts]
    total_nt = sum(len(utrs[t]) for t in selected)
    print(
        f"  {len(selected):,} readouts have a 3' UTR; {total_nt / 1e6:.1f} Mnt to fold"
    )

    guides_by_transcript = {t: guides for t in selected}

    engine = RNAplfoldEngine(config=config, batch_size=args.batch_size)
    print(f"folding with {engine.describe()['engine']} ...")

    def progress(done: int, total: int) -> None:
        elapsed = time.time() - started
        rate = done / elapsed if elapsed else 0
        remaining = (total - done) / rate if rate else 0
        print(
            f"  {done:,}/{total:,} transcripts  "
            f"[{elapsed:.0f}s elapsed, ~{remaining:.0f}s left]",
            flush=True,
        )

    lookup = build_lookup(
        engine, guides_by_transcript, utrs, progress=progress
    )
    print(f"  {lookup.describe()}")

    out = Path(args.out)
    lookup.save(out)
    print(f"wrote {out} ({out.stat().st_size / 1e6:.1f} MB)")
    print(f"elapsed: {time.time() - started:.1f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
