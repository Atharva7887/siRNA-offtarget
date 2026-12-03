"""Command-line entry point.

    sirna-ot doctor                      check the aligner is reachable
    sirna-ot fetch    --species human    download + checksum the pinned references
    sirna-ot verify   --species human    re-hash cached files against the manifest
    sirna-ot extract  --species human    derive 3' UTRs + gene map
    sirna-ot enumerate --species human --guide ACGU... --query-id CMP-001
    sirna-ot labels   --dataset deeprnai  build Level-2 labels + sensitivity report
    sirna-ot score    --dataset deeprnai  score the baselines on measured knockdown
"""

from __future__ import annotations

import argparse
from typing import Any
import sys
import time
from pathlib import Path

from sirna_ot.config import load_config
from sirna_ot.refdata.manifest import Manifest, manifest_path


def _human_bytes(count: int) -> str:
    size = float(count)
    for unit in ("B", "KiB", "MiB", "GiB"):
        if size < 1024 or unit == "GiB":
            return f"{size:.1f} {unit}"
        size /= 1024
    return f"{size:.1f} GiB"


def _progress_factory():
    state = {"last": 0.0, "name": None}

    def progress(name: str, done: int, total: int | None) -> None:
        now = time.monotonic()
        if name != state["name"]:
            state["name"] = name
            state["last"] = 0.0
        if now - state["last"] < 2.0 and (total is None or done < total):
            return
        state["last"] = now
        if total:
            pct = 100.0 * done / total
            print(
                f"  {name}: {_human_bytes(done)} / {_human_bytes(total)} ({pct:.0f}%)",
                file=sys.stderr,
            )
        else:
            print(f"  {name}: {_human_bytes(done)}", file=sys.stderr)

    return progress


def cmd_doctor(args, config) -> int:
    from sirna_ot.enumerate.align import AlignerError, Bowtie2Runner

    workdir = Path(config.paths.data_dir) / "work" / "doctor"
    workdir.mkdir(parents=True, exist_ok=True)
    runner = Bowtie2Runner(config=config.enumeration.near_match.bowtie2, workdir=workdir)
    print(f"runner:  {runner.describe()}")
    try:
        print(f"version: {runner.preflight()}")
    except AlignerError as exc:
        print(f"FAILED:  {exc}", file=sys.stderr)
        return 1
    return 0


def cmd_fetch(args, config) -> int:
    from sirna_ot.refdata.fetch import fetch_species

    started = time.monotonic()
    manifest = fetch_species(
        config,
        args.species,
        include_optional=args.include_optional,
        force=args.force,
        progress=_progress_factory(),
    )
    key, _ = config.species(args.species)
    print(f"\nmanifest content hash: {manifest.content_hash}")
    for entry in manifest.for_species(key):
        print(
            f"  {entry.role:<15} {entry.filename}  "
            f"{_human_bytes(entry.size_bytes)}  sha256={entry.sha256[:12]}..."
        )
    print(f"elapsed: {time.monotonic() - started:.1f}s")
    return 0


def cmd_verify(args, config) -> int:
    from sirna_ot.refdata.fetch import verify

    problems = verify(config, args.species)
    if problems:
        for problem in problems:
            print(f"PROBLEM: {problem}", file=sys.stderr)
        return 1
    manifest = Manifest.read(manifest_path(Path(config.paths.cache_dir)))
    print(f"OK — all cached files match the manifest ({manifest.content_hash[:12]}...)")
    return 0


def cmd_extract(args, config) -> int:
    from sirna_ot.refdata.extract import extract_three_prime_utrs

    started = time.monotonic()
    paths = extract_three_prime_utrs(config, args.species)
    for name, path in paths.items():
        print(f"  {name}: {path}")
    print(f"elapsed: {time.monotonic() - started:.1f}s")
    return 0


def _load_queries(args) -> list:
    from sirna_ot.enumerate.sites import Query

    if args.queries:
        queries = []
        with open(args.queries, "r", encoding="utf-8", newline=None) as handle:
            for lineno, line in enumerate(handle, 1):
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                fields = line.split("\t")
                if len(fields) < 2:
                    raise SystemExit(
                        f"{args.queries}:{lineno}: expected 'query_id<TAB>guide"
                        "[<TAB>passenger]'"
                    )
                queries.append(
                    Query(
                        query_id=fields[0],
                        guide=fields[1],
                        passenger=fields[2] if len(fields) > 2 and fields[2] else None,
                    )
                )
        if not queries:
            raise SystemExit(f"{args.queries} contained no queries")
        return queries
    if not args.guide:
        raise SystemExit("provide --guide or --queries")
    return [Query(query_id=args.query_id, guide=args.guide, passenger=args.passenger)]


def cmd_enumerate(args, config) -> int:
    from sirna_ot.enumerate.run import enumerate_candidates
    from sirna_ot.refdata.extract import extract_three_prime_utrs
    from sirna_ot.refdata.fetch import local_path

    key, ref = config.species(args.species)
    queries = _load_queries(args)
    routes = set(args.routes.split(","))

    utr_fasta = None
    transcript_fasta = None

    if "seed" in routes:
        derived = (
            Path(config.paths.cache_dir)
            / "refdata"
            / key
            / f"{ref.source}-{ref.release}"
            / "derived"
            / "three_prime_utr.fa"
        )
        if not derived.exists():
            print("3' UTR cache missing; extracting...", file=sys.stderr)
            extract_three_prime_utrs(config, key)
        utr_fasta = derived

    if "near_match" in routes:
        transcript_fasta = local_path(config, key, "transcripts")

    manifest = Manifest.read(manifest_path(Path(config.paths.cache_dir)))
    started = time.monotonic()
    result = enumerate_candidates(
        config,
        queries,
        species=key,
        utr_fasta=utr_fasta,
        transcript_fasta=transcript_fasta,
        manifest=manifest,
        output_dir=Path(args.output_dir) if args.output_dir else None,
    )
    elapsed = time.monotonic() - started

    print(f"candidates:  {len(result.candidates)}")
    print(f"table:       {result.table_path}")
    print(f"table sha256:{result.table_sha256}")
    print(f"provenance:  {result.provenance_path}")
    print(f"elapsed:     {elapsed:.1f}s")
    return 0


def cmd_labels(args, config) -> int:
    """Phase 3 (§5). Build labels and emit the sensitivity report.

    The report is the acceptance artefact: it shows how far conclusions move across all
    four strategies, so the strategy choice is visible as a choice rather than buried.
    """
    import json

    from sirna_ot.canonical import canonical_json, write_text_atomic
    from sirna_ot.labels import SuppliedSeedAnnotator, run_sensitivity
    from sirna_ot.labels.deeprnai import load as load_deeprnai

    if args.dataset != "deeprnai":
        raise SystemExit(f"unknown dataset {args.dataset!r}")

    started = time.time()
    print(f"loading {args.dataset} from {args.path} (split={args.split}) ...")
    dataset, supplied = load_deeprnai(args.path, split=args.split)
    print(
        f"  {len(dataset.records)} compounds, {len(dataset.measurements):,} "
        f"measurements, {len(dataset.conditions())} condition(s) "
        f"[{time.time() - started:.1f}s]"
    )
    for note in dataset.integrity.notes:
        print(f"  note: {note}")

    label_config = config.labels.to_label_config()
    # The supplied annotation is the dataset's own: its provenance travels into the
    # report, which is why it is passed explicitly rather than defaulted to.
    annotator = SuppliedSeedAnnotator(table=supplied)

    print(f"\nrunning all four strategies (configured: {label_config.strategy}) ...")
    report = run_sensitivity(dataset, label_config, annotator=annotator)
    print()
    print(report.render())

    if args.report:
        path = Path(args.report)
        path.parent.mkdir(parents=True, exist_ok=True)
        # Canonical JSON: sorted keys, one float format, LF -- so the same input
        # regenerates a byte-identical report (principle 4).
        write_text_atomic(path, canonical_json(report.to_dict()))
        print(f"\nwrote {path}")
    print(f"elapsed: {time.time() - started:.1f}s")
    return 0


def cmd_score(args, config) -> int:
    """Phase 3.5. Score the baselines against measured knockdown (§4 x §5).

    The first time anything in this repo is measured against real silencing rather than
    against published predictions or synthetic data.
    """
    from sirna_ot.canonical import canonical_json, write_text_atomic
    from sirna_ot.enumerate.readout_sites import enumerate_readout_sites, load_utr_fasta
    from sirna_ot.labels import SuppliedSeedAnnotator, build_strategy
    from sirna_ot.labels.benchmark import score_baselines
    from sirna_ot.labels.deeprnai import load as load_deeprnai
    from sirna_ot.refdata.fetch import species_cache_dir
    from sirna_ot.refdata.sources import file_by_role

    def resolve_role_filename(species_ref, role: str) -> str:
        return file_by_role(species_ref, role).filename

    if args.dataset != "deeprnai":
        raise SystemExit(f"unknown dataset {args.dataset!r}")

    started = time.time()
    key, ref = config.species(args.species)
    utr_path = (
        species_cache_dir(Path(config.paths.cache_dir), key, ref)
        / "derived"
        / "three_prime_utr.fa"
    )

    print(f"loading {args.dataset} ...")
    dataset, supplied = load_deeprnai(args.path, split=args.split)
    print(
        f"  {len(dataset.records)} compounds, {len(dataset.measurements):,} measurements"
    )

    print(f"loading 3' UTRs from {key} ({ref.source}-{ref.release}) ...")
    utrs = load_utr_fasta(utr_path)
    guides = sorted({record.guide.upper() for record in dataset.records})
    transcripts = sorted({m.transcript_id for m in dataset.measurements})
    print(f"  {len(utrs):,} UTRs available; {len(transcripts):,} readouts requested")

    print("enumerating seed sites (our Phase-1 route) ...")
    sites = enumerate_readout_sites(guides, utrs, transcripts=transcripts)
    described = sites.describe()
    print(
        f"  {described['pairs_enumerated']:,} pairs, "
        f"{described['pairs_with_at_least_one_site']:,} with >=1 site, "
        f"{described['missing_transcripts']} readout(s) had no 3' UTR "
        f"[{time.time() - started:.1f}s]"
    )
    # Flatten to the (guide, transcript) keying the benchmark expects. Only pairs with
    # at least one site are present; the rest are genuine zeros, which is exactly what
    # `on_missing_pair="zero"` means here -- every guide WAS enumerated against every
    # transcript, so an absent pair is "searched, nothing found", not "unsearched".
    site_counts = {
        (guide, transcript_id): tally
        for guide, per_transcript in sites.counts.items()
        for transcript_id, tally in per_transcript.items()
    }

    mismatch_positions = None
    near_match_counts = None
    if args.with_near_match:
        from sirna_ot.enumerate.align import near_match_search
        from sirna_ot.enumerate.readout_sites import write_transcript_subset
        from sirna_ot.enumerate.sites import Query

        print()
        print("running the near-match route (§3.3, bowtie2 --nofw, exhaustive) ...")
        t_nm = time.time()
        rna_fasta = (
            species_cache_dir(Path(config.paths.cache_dir), key, ref)
            / resolve_role_filename(ref, "transcripts")
        )
        nm_dir = Path(config.paths.data_dir) / "work" / "nearmatch_readouts"
        subset = nm_dir / "readout_transcripts.fa"
        nm_dir.mkdir(parents=True, exist_ok=True)
        if not subset.exists():
            write_transcript_subset(rna_fasta, transcripts, subset)
        candidates = near_match_search(
            config,
            key,
            [Query(query_id=g, guide=g) for g in guides],
            subset,
            nm_dir,
            index_prefix="readouts",
        )
        # Keep the BEST (fewest-mismatch) site per pair: siDirect's specificity window
        # asks whether a near-perfect match exists, and the closest one is the binding
        # constraint. Positions are already in guide 5'->3' coordinates (align.py
        # re-maps them), so they can be handed over unchanged.
        best: dict[tuple[str, str], Any] = {}
        counts: dict[tuple[str, str], dict[str, int]] = {}
        for candidate in candidates:
            pair = (candidate.query_id, candidate.transcript_id)
            counts.setdefault(pair, {})
            counts[pair][candidate.assessed_strand] = (
                counts[pair].get(candidate.assessed_strand, 0) + 1
            )
            if candidate.assessed_strand != "guide":
                continue
            # `guide_position` is 1-based in guide 5'->3' coordinates, not alignment
            # coordinates -- align.py re-maps reverse-strand hits precisely so that
            # siDirect's specificity window (positions 2..20) means the same thing on
            # every transcript. Using an alignment-space position here would mirror
            # the window and silently score the wrong end of the guide.
            positions = tuple(sorted(m.guide_position for m in candidate.mismatches))
            previous = best.get(pair)
            if previous is None or len(positions) < len(previous):
                best[pair] = positions
        mismatch_positions = best
        near_match_counts = counts
        print(
            f"  {len(candidates):,} near-match site(s) over "
            f"{len({c.transcript_id for c in candidates}):,} transcript(s); "
            f"{len(best):,} pair(s) carry guide-strand geometry "
            f"[{time.time() - t_nm:.1f}s]"
        )

    label_config = config.labels.to_label_config()
    if args.label_strategy:
        from dataclasses import replace as _replace

        label_config = _replace(label_config, strategy=args.label_strategy)
    print(f"\nbuilding labels (strategy={label_config.strategy}) ...")
    annotator = SuppliedSeedAnnotator(table=supplied)
    label_set = build_strategy(label_config, annotator=annotator).label(dataset)
    print(f"  {label_set.n:,} labels at unit {label_set.unit}")

    split_types = tuple(s for s in args.splits.split(",") if s)
    print(
        f"\nscoring baselines across {split_types} splits "
        f"({args.folds} folds, {args.resamples} bootstrap resamples) ..."
    )
    report = score_baselines(
        dataset,
        label_set,
        site_counts,
        config,
        near_match_counts=near_match_counts,
        mismatch_positions=mismatch_positions,
        threshold=args.threshold,
        split_types=split_types,
        n_folds=args.folds,
        n_resamples=args.resamples,
    )
    print()
    print(report.render())

    if args.report:
        path = Path(args.report)
        path.parent.mkdir(parents=True, exist_ok=True)
        payload = report.to_dict()
        payload["enumeration"] = described
        write_text_atomic(path, canonical_json(payload))
        print(f"\nwrote {path}")
    print(f"elapsed: {time.time() - started:.1f}s")
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="sirna-ot", description=__doc__)
    parser.add_argument("--mode", default="public", help="config mode (default: public)")
    sub = parser.add_subparsers(dest="command", required=True)

    doctor = sub.add_parser("doctor", help="check the aligner is reachable")
    doctor.set_defaults(func=cmd_doctor)

    fetch = sub.add_parser("fetch", help="download and checksum pinned references")
    fetch.add_argument("--species", default=None)
    fetch.add_argument("--include-optional", action="store_true")
    fetch.add_argument("--force", action="store_true")
    fetch.set_defaults(func=cmd_fetch)

    verify_cmd = sub.add_parser("verify", help="re-hash cached files")
    verify_cmd.add_argument("--species", default=None)
    verify_cmd.set_defaults(func=cmd_verify)

    extract = sub.add_parser("extract", help="derive 3' UTRs and the gene map")
    extract.add_argument("--species", default=None)
    extract.set_defaults(func=cmd_extract)

    enum = sub.add_parser("enumerate", help="run Level 1 enumeration")
    enum.add_argument("--species", default=None)
    enum.add_argument("--guide", default=None)
    enum.add_argument("--passenger", default=None)
    enum.add_argument("--query-id", default="QUERY")
    enum.add_argument("--queries", default=None, help="TSV: query_id, guide[, passenger]")
    enum.add_argument("--routes", default="seed,near_match")
    enum.add_argument("--output-dir", default=None)
    enum.set_defaults(func=cmd_enumerate)

    labels = sub.add_parser(
        "labels", help="build Level-2 labels and emit the §5 sensitivity report"
    )
    labels.add_argument("--dataset", default="deeprnai")
    labels.add_argument(
        "--path",
        default="data/raw/deeprnai/deeprnai_dataset.csv.gz",
        help="path to the dataset file",
    )
    labels.add_argument(
        "--split", default="all", choices=["all", "train", "test"],
        help="DeepRNAi's own predefined split (it is target-disjoint)",
    )
    labels.add_argument("--report", default=None, help="write the report JSON here")
    labels.set_defaults(func=cmd_labels)

    score = sub.add_parser(
        "score", help="score the baselines against measured knockdown (§4 x §5)"
    )
    score.add_argument("--dataset", default="deeprnai")
    score.add_argument(
        "--path", default="data/raw/deeprnai/deeprnai_dataset.csv.gz"
    )
    score.add_argument(
        "--species", default="human_refseq",
        help="reference whose 3' UTRs the readouts are scored against",
    )
    score.add_argument("--split", default="all", choices=["all", "train", "test"])
    score.add_argument(
        "--label-strategy", default=None,
        help="override config labels.strategy for this run",
    )
    score.add_argument(
        "--threshold", type=float, default=None,
        help="required for a continuous label set; binarises it",
    )
    score.add_argument(
        "--splits", default="project,compound",
        help="comma-separated split types; random_row is costly at this scale",
    )
    score.add_argument("--folds", type=int, default=5)
    score.add_argument("--resamples", type=int, default=400)
    score.add_argument(
        "--with-near-match", action="store_true",
        help="also run the near-match route, supplying mismatch geometry so the "
             "siDirect specificity rule is not degenerate",
    )
    score.add_argument("--report", default=None)
    score.set_defaults(func=cmd_score)

    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    config = load_config(args.mode)
    return args.func(args, config)


if __name__ == "__main__":
    raise SystemExit(main())
