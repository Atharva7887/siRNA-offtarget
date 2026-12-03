# Phase 1 results — full human transcriptome

First end-to-end run against a real reference, not fixtures.

**Reference:** GENCODE v50 / GRCh38, manifest content hash `501993fe472c…`
**Machine:** Windows 11, 8 cores available to Docker, 8 GiB WSL allocation
**Date:** 2026-12-03

---

## Scale of the reference

| | |
|---|---|
| Transcripts seen (pc_transcripts) | **382,428** |
| 3′ UTRs extracted | **357,575** (93.5%) |
| Transcripts with no annotated 3′ UTR | 24,853 (6.5%) |
| 3′ UTR FASTA | 597 MiB |
| bowtie2 index | **2,167 MiB** |

## Timing

| Stage | Time | Notes |
|---|---|---|
| Download 299 MiB | ~5 min | after the parallel/retry fix; was failing entirely before |
| 3′ UTR extraction | **14.2 s** | one-off per reference release |
| bowtie2-build | **25.0 min** | one-off per reference release, 8 threads, peak 4.5 GiB |
| Seed route, 6 queries | **55 s** | ≈ 9 s per query |
| Near-match, 6 queries | **12.1 min** | ≈ 121 s per query, single-threaded |

**One-off cost per reference release: ~25 min.** Everything after that is cached.

**Marginal cost per compound (both strands): ≈ 4.3 min**, dominated by the near-match
alignment. A 500-compound client set is therefore ~36 CPU-hours — trivially
parallelisable across compounds, since each is independent. This is the number to
quote when scoping an engagement.

> The near-match search is **viable at full exhaustiveness**. It was the main open
> risk in Phase 1 — `-a` (report every alignment) with a permissive score budget could
> have been intractable. It is not. No narrowing of §3.3 is required.

## Candidate counts

Three guides differing **only** in seed (positions 2–8); identical 5′ base and 13 nt
3′ tail. Seeds are the extremes of the siSPOTR POTS distribution.

### Seed route (3′ UTRs)

| Guide | POTS | 8mer | 7mer-m8 | 7mer-A1 | 6mer | Guide total |
|---|---|---|---|---|---|---|
| clean | 5.2 | 106 | 553 | 380 | 2,204 | **3,243** |
| median | 249.3 | 8,576 | 36,558 | 18,070 | 74,056 | **137,260** |
| promiscuous | 5,095.5 | 731,693 | 281,613 | 281,613 | 288,709 | **1,583,628** |

### Near-match route (full transcripts, ≤3 mismatches + wobbles/bulges)

| Guide | Guide strand | Passenger strand | Total |
|---|---|---|---|
| clean | 1,366 | 1,906 | **3,272** |
| median | 6,478 | 3,420 | **9,898** |
| promiscuous | 10,874 | 7,294 | **18,168** |

---

## What the numbers tell us

### 1. Level 1 over-produces, quantified

**Even the cleanest seed of all 16,384 yields 3,243 seed sites plus 3,272 near-matches.**
Under ICH S13 each identified off-target invites experimental follow-up. This is the
commercial case in one figure: the value is not in finding candidates, it is in
**cutting the list at fixed recall**.

### 2. Seed counts track published POTS within a factor of two

| Step | Observed ratio | POTS ratio |
|---|---|---|
| clean → median | 42× | 48× |
| median → promiscuous | 11.5× | 20× |

Independent evidence that our enumerator behaves like the published method, on a
reference 13 years newer. Not a validation of POTS itself — that is Phase 2, against
the 16,384-row fixture.

### 3. The two routes are not redundant — they scale differently

Seed counts span **490×** across the three guides; near-match counts span only **5.6×**.
Expected, and worth stating plainly: the seed route is driven entirely by seed
identity, while the near-match route measures full-length complementarity, which the
seed barely influences. **A guide can be clean by seed and still carry near-matches.**
Dropping either route would lose real candidates.

### 4. Two internal consistency checks passed

**Exact equality of 7mer-m8 and 7mer-A1 for the poly-U seed** (281,613 each) looked
like a bug. It is mathematically required: for a poly-A target core, each maximal run
of ≥7 A's contributes exactly one of each class. Verified at run lengths 6, 7, 8, 12.

**Passenger seed counts are identical across all three guides, but passenger
near-match counts are not.** Also required: passenger = revcomp(guide), so the
passenger's *seed* (its positions 2–8) derives from the guide's 3′ tail, which is held
constant by the benchmark design — while the *full* passenger sequence varies with
guide positions 2–8. The two routes disagreeing in exactly this way is a sign both are
reading the strand correctly.

---

## Caveats

- **The promiscuous guide is pathological by design.** A poly-U seed is the most
  promiscuous of all 16,384 *and* a pol III terminator. Its counts bound the worst
  case; they are not a plausible drug candidate's burden.
- **The benchmark holds the 3′ tail constant**, so passenger-strand seed counts carry
  no information for comparing guides. Fix before reusing this benchmark for anything
  but scale measurement.
- **Counts are candidate sites, not predicted off-targets.** Level 2 has not been
  built. Nothing here says which transcripts actually fall.
- **No cross-check against TargetScanTools yet** (§3.2). Our site typing matches the
  stated TargetScan convention and the internal checks above, but an external
  comparison is still outstanding.
- Only human. Rat and cynomolgus near-match work today; their 3′ UTR extraction needs
  GTF parsing and currently raises `NotImplementedError`.

## Reproducing

```bash
sirna-ot fetch   --species human
sirna-ot verify  --species human
python scripts/benchmark_transcriptome.py --routes seed       --out reports/seed
python scripts/benchmark_transcriptome.py --routes near_match --out reports/nearmatch
```

Candidate tables and provenance (pipeline commit, parameters, seeds, manifest hash,
table SHA256) are written per route under `reports/`.
