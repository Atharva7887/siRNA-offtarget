# POTS validation fixture — specification

How to use the original siSPOTR precomputed table to validate our Phase 2 POTS
reimplementation, and what a *legitimate* discrepancy looks like versus a bug.

Source: `sispotr-project/base/pots_human_7_05072012.txt` (16,384 rows = complete 4⁷).
Derived by reading the siSPOTR Java source, not from documentation.

> **The original table is a test fixture, not an input.** §10 forbids hardcoding a
> reference build or a POTS threshold. We compute POTS on GENCODE v50 and *compare*
> against this 2012 table. The file is GPL-licensed repo content and must not ship.

---

## 1. The orientation trap — read this first

**The 7-mer key is the TARGET-SENSE 7-mer, `revcomp(guide nt 2–8)` — NOT the guide seed.**

This is the highest-risk source of a spurious "our implementation disagrees" result.
Keyed the wrong way round, every lookup returns a real-looking number for the wrong
seed, and nothing errors.

Evidence from the source:
- `SeqRefLookup.java:45-54` computes `xmerRC = reverseDNAComplement(guide[1:8])` and
  looks up POTS with **`xmerRC`**.
- `Fragment.java:84` takes `pots_nt` from the **target** 21-mer at positions 14–20.
- The repo's *older* `pots_old.txt` is keyed the other way (`7mer(2-8)`, guide-sense).
  Spearman against the 2012 table: **0.9158 same-orientation vs 0.9987
  reverse-complement** — the convention flipped between versions.

Worked example to use as a unit test:

```
guide  5'->3'   UUCACAGUGGCUAAGUUCCGC
guide nt 2-8    TCACAGT
POTS/SPS key    ACTGTGA          <- revcomp(guide 2-8), target-sense
```

Our `seed.py` works in guide-sense throughout, so the adapter must reverse-complement
at the lookup boundary and nowhere else.

---

## 2. Column 3 is SPS — identified, and free for us

Column 3 (unlabelled in the POTS file) is **SPS, Seed Pairing Stability: ΔG°37 of the
7-bp Watson–Crick RNA duplex, kcal/mol** (Garcia et al. 2011, Bartel lab).

Proven two independent ways:
- **Byte-identical** to `base/src/main/resources/seedsps-20120813.tab`, whose header
  reads `Seed<TAB>SPS(deltaG0)`. 16,384/16,384 exact matches.
- **Reproduced from first principles** using the Xia/Turner 1998 nearest-neighbour
  parameters (helix init +4.09, terminal-AU penalty +0.45/end): max absolute error
  **0.0000** across all 16,384 rows at the file's 2 d.p.

Why this matters for Phase 2: §4.1 requires a seed–target duplex Tm using nearest-
neighbour RNA thermodynamics, and notes the 2009 siDirect rule rests on 1986 Freier
parameters. This column is a **16,384-row ground-truth fixture for our modern-parameter
thermodynamics**, independent of any transcriptome. It validates the thermodynamic code
even before any reference data is downloaded.

Useful invariant: **SPS is exactly reverse-complement symmetric** (0/16,384 violations),
as nearest-neighbour thermodynamics requires. POTS is not (16,384/16,384 asymmetric) —
it is a strand-specific count. A symmetry check distinguishes the two instantly.

---

## 3. What the fixture can and cannot validate

The table stores a **collapsed scalar**. Per-class site counts are *not* recoverable:
they lived in an external `human_TSout_TPOTS.tab` (7 columns: tpots, seed, geneid,
8mer, 7merm8, 7merm1a, 6mer) which is **not in the repo**. `TSout` is near-certainly
TargetScan output.

| Can validate | Cannot validate |
|---|---|
| Scalar POTS per target-sense 7-mer | Per-class counts n8 / n7m8 / n7A1 / n6 |
| Rank order and percentile | The probability weights themselves |
| The core6 grouping structure (below) | Which exact TargetScan version was used |
| SPS / thermodynamics, exactly | The 3' UTR set used |

**The weights are nowhere in the codebase.** Grepping for 14.6 / 7.7 / 6.6 / 3.6 and
their decimal forms returns nothing — they were applied offline. Boudreau et al. 2013
remains the only source. This supports treating them as refittable (§4.2) rather than
inheriting them.

**Structural invariant worth testing.** Under the additive TargetScan model, keys
sharing a `core6` (positions 2–7) should share most of their POTS. Measured intraclass
correlation on the original table:

| Grouping | ICC (raw) | ICC (log) |
|---|---|---|
| **positions 2–7 (the real core6)** | **0.9649** | **0.9888** |
| positions 1–6 (control) | 0.7209 | 0.8043 |
| positions 1–3 + 5–7 (control) | 0.6043 | 0.6415 |

Our reimplementation should reproduce this structure. If it does not, the site-class
logic is wrong even if the scalar correlation looks acceptable.

---

## 4. Expected agreement — set this threshold before looking

**Do not expect ρ > 0.99 against GRCh38/GENCODE v50.** Two runs of the *same* pipeline
on the *same* species, 2011 vs 2012, agree at only **ρ = 0.9869**, with the maximum POTS
rising ~40% as the 3' UTR set grew.

> **Acceptance: Spearman ρ in the 0.95–0.99 band against the 2012 fixture is a PASS.**
> Below ~0.95 indicates a real bug. Above 0.999 is suspicious — it would suggest we have
> accidentally reused their UTR set rather than built our own.

The divergence is itself a deliverable: it quantifies what 13 years of annotation change
is worth, which is exactly the argument for not shipping 2012 numbers.

---

## 5. Convention details to match exactly

Site classes are **mutually exclusive** — an 8mer is not also counted as 7mer-m8 plus
7mer-A1. Double-counting inflates scores in a core6-dependent way.

The definitions in siSPOTR's own help text match the TargetScan convention our
`seed.py` already implements (A1 = adenosine in the **target** opposite position 1,
independent of g1 identity). **No deviation found.** Note there is no classification
code in the Java at all — it was done offline, so the help text is the only statement
of convention.

POTS is **a flat additive sum over all 3' UTRs**: no context score, no context++, no
conservation filter, no AU-content or site-position terms. If we validate against
TargetScan 7/8 context++ output we will diverge systematically.

Reproduce exactly if comparing percentiles: `rank / N` over POTS sorted **descending**,
0-based, **no tie handling**.

Missing-key fallback in the original returns **1000.00** — harmless on a complete table,
a silent trap on a sparse one. We should raise instead.

---

## 6. Passenger strand — we are extending, not reproducing

**siSPOTR never scores the passenger strand.** POTS is computed for the guide seed only;
`pots_double` is assigned from the same `pots_nt`.

What it does with the passenger strand is *strand-bias filtering*, not scoring:
constructing the passenger with dTdT overhangs, introducing G:U wobbles to bias RISC
loading, and rejecting fragments on 5'-end stability and position rules.

Our pipeline assesses both strands (§3.3). That is a **deliberate extension**, and any
comparison against the original fixture must be made on the **guide strand only** —
otherwise we would be comparing a two-strand score against a one-strand one.

---

## 7. Known-unknowns

1. **Genome build and 3' UTR set: NOT DETERMINED.** Zero mentions of hg18/hg19/GRCh/
   Ensembl/UCSC/annotation version anywhere in the repo. Git history is a single
   squashed 2014 commit. Filenames give only dates (2012-05-07, 2011-09-02).
   *Hypothesis, unverified:* TargetScan 6.0/6.1 UTR sets, RefSeq-based on hg18/hg19.
   Must be confirmed from Boudreau et al. 2013, not assumed.
2. Whether TargetScan proper was run, or its rules reimplemented — circumstantial only.
3. Tissue-specific POTS tables (177 tissues, per the help text) are not in the repo.
