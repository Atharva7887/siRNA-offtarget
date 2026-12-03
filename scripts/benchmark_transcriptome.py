"""Phase 1 scale benchmark on a full transcriptome.

Answers the questions fixtures cannot: how long does each stage take, and how many
candidates does one guide actually produce against a real reference?

The three guides differ ONLY in their seed (guide positions 2-8); the 5' base and the
13 nt 3' tail are identical, so any difference in candidate count is attributable to
the seed alone. Their seeds are the extremes of the original siSPOTR POTS
distribution, bracketing roughly a 1000-fold range of predicted off-target burden:

    clean        seed TACGCGC   POTS    5.2   least promiscuous of all 16,384 7-mers
    median       seed TGGGTCT   POTS  249.3
    promiscuous  seed TTTTTTT   POTS 5095.5   most promiscuous. Also a pol III
                                              terminator, so pathological by design --
                                              a worst-case stress test, not a
                                              plausible drug candidate.

Orientation: POTS keys are TARGET-sense, so guide seed = reverse_complement(key).
See docs/pots_validation_spec.md -- getting this backwards is silent and costly.

Usage:
    python scripts/benchmark_transcriptome.py --routes seed
    python scripts/benchmark_transcriptome.py --routes near_match --timeout 3600
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from sirna_ot.canonical import canonical_json, write_text_atomic  # noqa: E402
from sirna_ot.config import load_config  # noqa: E402
from sirna_ot.enumerate.sites import Query  # noqa: E402

TAIL = "GCATCTGACTGTA"  # shared 3' portion, 13 nt
GUIDES = {
    "clean": "A" + "TACGCGC" + TAIL,
    "median": "A" + "TGGGTCT" + TAIL,
    "promiscuous": "A" + "TTTTTTT" + TAIL,
}


def stage(name: str):
    class _Timer:
        def __enter__(self):
            print(f"\n=== {name} ===", flush=True)
            self.t0 = time.monotonic()
            return self

        def __exit__(self, *exc):
            self.elapsed = time.monotonic() - self.t0
            print(f"--- {name}: {self.elapsed:.1f}s", flush=True)
            return False

    return _Timer()


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--routes", default="seed")
    parser.add_argument("--species", default="human")
    parser.add_argument("--mode", default="public")
    parser.add_argument("--out", default=None)
    args = parser.parse_args()

    config = load_config(args.mode)
    species = args.species
    routes = {r.strip() for r in args.routes.split(",") if r.strip()}
    queries = [Query(query_id=name, guide=seq) for name, seq in sorted(GUIDES.items())]

    for query in queries:
        print(f"{query.query_id:14} {query.guide}  seed(2-8)={query.guide[1:8]}")

    results: dict[str, object] = {"routes": sorted(routes), "species": species}

    from sirna_ot.refdata.extract import extract_three_prime_utrs
    from sirna_ot.refdata.fetch import local_path
    from sirna_ot.refdata.manifest import Manifest, manifest_path

    manifest = Manifest.read(manifest_path(Path(config.paths.cache_dir)))
    _, ref = config.species(species)
    derived = (
        Path(config.paths.cache_dir)
        / "refdata"
        / species
        / f"{ref.source}-{ref.release}"
        / "derived"
    )

    utr_fasta = None
    transcript_fasta = None

    if "seed" in routes:
        utr_fasta = derived / "three_prime_utr.fa"
        if not utr_fasta.exists():
            with stage("extract 3' UTRs") as t:
                extract_three_prime_utrs(config, species)
            results["extract_seconds"] = round(t.elapsed, 1)
        stats = json.loads((derived / "extract_stats.json").read_text(encoding="utf-8"))
        print(f"    {stats}")
        results["extract_stats"] = stats
        results["utr_fasta_mib"] = round(utr_fasta.stat().st_size / 1048576, 1)

    if "near_match" in routes:
        transcript_fasta = local_path(config, species, "transcripts")
        workdir = Path(config.paths.data_dir) / "work" / species
        from sirna_ot.enumerate.align import Bowtie2Runner, build_index

        runner = Bowtie2Runner(
            config=config.enumeration.near_match.bowtie2, workdir=workdir
        )
        workdir.mkdir(parents=True, exist_ok=True)
        if not (workdir / "transcripts.1.bt2").exists() and not (
            workdir / "transcripts.1.bt2l"
        ).exists():
            with stage("bowtie2-build (one-off)") as t:
                build_index(runner, transcript_fasta, "transcripts")
            results["index_build_seconds"] = round(t.elapsed, 1)
        index_mib = sum(
            p.stat().st_size for p in workdir.glob("transcripts.*.bt2*")
        ) / 1048576
        results["index_mib"] = round(index_mib, 1)
        print(f"    index size: {index_mib:.1f} MiB")

    from sirna_ot.enumerate.run import enumerate_candidates

    with stage(f"enumerate ({','.join(sorted(routes))})") as t:
        result = enumerate_candidates(
            config,
            queries,
            species=species,
            utr_fasta=utr_fasta,
            transcript_fasta=transcript_fasta,
            manifest=manifest,
            output_dir=Path(args.out) if args.out else None,
        )
    results["enumerate_seconds"] = round(t.elapsed, 1)
    results["n_candidates"] = len(result.candidates)
    results["table_sha256"] = result.table_sha256

    per_query: dict[str, dict[str, int]] = {}
    for candidate in result.candidates:
        bucket = per_query.setdefault(candidate.query_id, {})
        key = f"{candidate.assessed_strand}:{candidate.site_class}"
        bucket[key] = bucket.get(key, 0) + 1
        bucket["TOTAL"] = bucket.get("TOTAL", 0) + 1
    results["per_query"] = per_query

    print("\n=== candidates per query ===")
    for name in sorted(per_query):
        print(f"\n{name}  ({GUIDES[name]})")
        for key in sorted(per_query[name]):
            if key != "TOTAL":
                print(f"    {key:28} {per_query[name][key]:>9,}")
        print(f"    {'TOTAL':28} {per_query[name]['TOTAL']:>9,}")

    # Name the file after the routes run. A fixed name meant the second invocation
    # silently overwrote the first one's numbers.
    slug = "_".join(sorted(routes))
    out = Path(config.paths.reports_dir) / f"benchmark_phase1_{slug}.json"
    write_text_atomic(out, canonical_json(results))
    print(f"\nwrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
