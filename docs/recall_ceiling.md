# The recall ceiling — what a hybridisation model can and cannot explain

Phase 3.5 scored the seed route against a transcript-level DE label and found candidate
reduction at 90% recall to be exactly **1.000** — none at all. This document establishes
why, rules out the obvious fix, and restates the commercial number against a target that
is actually reachable.

**Headline: only about a third of measured knockdown is attributable to hybridisation
evidence of any kind we can compute. Within that third the pipeline delivers 7–28×
candidate reduction. Above it, nothing can.**

---

## 1. The question

49.2% of downregulated transcripts (22,753 of 46,228) carry no canonical seed site, so a
seed-only score cannot reach 90% recall while discarding anything. Two explanations were
on the table:

- **(a)** Those transcripts fell by hybridisation the seed route does not model —
  near-perfect matches, non-canonical sites. *Fixable by enumerating more.*
- **(b)** They did not fall by hybridisation at all — cytotoxicity, secondary effects,
  FDR noise. *Not fixable by any model, because the target is mis-specified.*

These have opposite implications for the build order, so they were worth separating
before spending Phase 4 on features.

## 2. Measuring it without circularity

It is tempting to redefine a "true off-target" as *downregulated **and** carrying a seed
site*. That is circular: the label would be defined by the feature being scored, and the
resulting metric would measure nothing.

`labels/attributable.py` instead uses the standard epidemiological decomposition, which
touches only **rates**:

```
RR  = P(down | evidence) / P(down | no evidence)
AF  = (RR - 1) / RR                                attributable fraction among exposed
PAF = AF x positives_exposed / positives_total     the ceiling
```

`PAF` is an upper bound on the recall any predictor built on that evidence can
meaningfully achieve — the rest of the positives fell for reasons the evidence does not
describe. Rates are combined across baseline-expression strata (Mantel–Haenszel), because
in this data the share of seed-bearing transcripts falls from 30.1% in the lowest
expression decile to 15.0% in the highest.

**What it deliberately does not do** is say *which* transcripts are attributable. That is
a population quantity; per-transcript attribution is not identified by this data, and
claiming it would reintroduce the circularity by the back door.

## 3. The near-match route, run in full

bowtie2 2.5.5 (digest-pinned container), `--nofw`, exhaustive, over the 9,189 readout
transcripts for all 227 guides across both strands — **53,701 sites in 93 s**:

| | |
|---|---|
| sites found | 53,701 (guide 32,027 / passenger 21,674) |
| transcripts hit | 7,975 of 9,189 |
| guides with ≥1 hit | 227 of 227 |
| by mismatch count | 0 mm: 694 · 1 mm: 2,904 · 2 mm: 11,831 · 3 mm: 38,272 |

## 4. The answer: explanation (b)

| evidence | risk ratio | AF among exposed | **recall ceiling** [95% CI] | share of pairs exposed |
|---|---|---|---|---|
| canonical seed site | 2.85 | 64.9% | **32.9%** [26.1%, 40.0%] | 26.8% |
| near-match, guide strand | 2.74 | 63.4% | **2.1%** [1.3%, 2.9%] | 1.2% |
| near-match, either strand | 2.11 | 52.7% | **2.3%** [1.3%, 3.1%] | 2.1% |
| **seed OR near-match** | 2.88 | 65.2% | **34.1%** [27.5%, 41.3%] | 27.8% |

**Near-match is a real effect and is not the missing piece.** Its per-pair risk is as
strong as a seed site's — transcripts carrying a guide-strand near-match fall at 6.73%
against a 2.48% background, a slightly *higher* down-rate than seed-bearing transcripts
(4.79%) — but it is far too rare. It covers 1.2% of pairs, so adding it raises the
ceiling from 32.9% to 34.1%: **1.2 percentage points.**

That rules out (a). Roughly **two thirds of measured down-calls are not attributable to
any hybridisation evidence the pipeline can compute**, which is what explanation (b)
predicts and what the Phase-3 sensitivity report already implied at compound level
(SIDP492: 2,031 transcripts silenced at a seed odds ratio of 1.17).

## 5. The commercial number, against a reachable target

Candidate reduction over 1,829,111 (compound, condition, transcript) rows:

| recall target | POTS (seed only) | POTS + near-match |
|---|---|---|
| 10% | keep 3.55% — **28.2×** | keep 3.72% — 26.9× |
| 20% | keep 7.10% — **14.1×** | keep 7.90% — 12.7× |
| 30% | keep 12.62% — **7.9×** | keep 12.23% — 8.2× |
| **33% (the ceiling)** | keep 13.52% — **7.4×** | keep 14.36% — 7.0× |
| 40% | keep 18.06% — 5.5× | keep 18.08% — 5.5× |
| 50% | keep 26.36% — 3.8× | keep 26.21% — 3.8× |
| 90% | keep 89.96% — **1.1×** | keep 89.64% — 1.1× |

Two readings of the same table:

- **Within the attainable range the deterministic enumeration already delivers real
  commercial value** — a 7–28× cut in the candidate list, with no model at all.
- **Above the ceiling it collapses to nothing**, and would do so for any predictor built
  on this evidence, however sophisticated.

The near-match column is not an improvement. Its combination weight is a placeholder, not
fitted, so the small differences either way are noise; the honest summary is that it does
not move the curve.

## 6. What this means for the engagement

The README states the commercial proposition as "cutting the candidate list at a fixed,
high recall of true off-targets". This work sharpens **"true off-target"**, and that
definition is now the live question for the client, not a modelling detail:

- If a true off-target means **a transcript silenced through hybridisation**, the
  pipeline is on track and already delivers 7–28× reduction.
- If it means **any transcript that measurably falls after dosing**, then ~66% of them
  are out of reach of any hybridisation-based method, and a 90%-recall acceptance
  criterion cannot be met by this approach — nor, on this evidence, by anyone else's.

**Recommendation:** set the acceptance criterion in terms of hybridisation-mediated
off-targets, and report the attributable fraction alongside, so the bound is explicit
rather than discovered during validation. Where a client insists on total-DE recall, say
up front that the achievable ceiling is ~34% and that the residual is assay and biology,
not model error.

## 7. Caveats

- **One dataset, nine projects.** The §6.3 harness reports this evaluation as
  UNDERPOWERED (9 held-out projects give 20% power to detect ρ=0.45 where 41 are needed).
  The ceiling has a CI of roughly ±7 points and should be re-estimated on client data.
- **The ceiling is threshold-dependent.** It is computed at log2FC < −0.5 and FDR < 0.05.
  A stricter cut-off removes more noise-driven positives and should raise it; that
  sensitivity has not been run.
- **No dose.** DeepRNAi records none, and off-target burden is steeply dose-dependent
  (§5), so none of this is conditioned on dose.
- **Non-canonical hybridisation is not fully excluded.** The near-match route used
  `max_mismatches=3` with a wobble allowance and single-nucleotide bulges. Sites beyond
  that budget, and seed sites outside the 3' UTR, were not enumerated; both would nibble
  at the residual rather than overturn it, given how rare 3-mismatch hits already are
  relative to the gap being explained.
