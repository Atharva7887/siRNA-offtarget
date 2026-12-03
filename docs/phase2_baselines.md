# Phase 2 — baselines (§4)

Three baselines, one metric object. Every learned model that follows is compared
against all three on the same split, in the same shape. **Date:** 2026-12-03.

---

## 1. Thermodynamics, validated exactly

`src/sirna_ot/thermo.py` implements nearest-neighbour RNA duplex thermodynamics with
**Xia et al. (1998) / Turner 2004** parameters.

| Check | Result |
|---|---|
| siSPOTR SPS table, all 7-mers | **16,384 / 16,384 exact at 2 dp** |
| Maximum absolute error | **0.000000 kcal/mol** |
| `AAAAAAA` (least stable) | −0.59, hand-derived and published value agree |
| `GGGGGGC` (most stable) | −15.63, likewise |
| Reverse-complement symmetry | holds for all 16,384 |

This validates the thermodynamic core **before any reference data is involved** — it is
pure arithmetic over a published parameter table, so it isolates that layer completely.

The fixture (`seedsps-20120813.tab`) is **not committed**: siSPOTR is GPL and the table
is a repo artefact. Tests locate it by path and skip with an explanation if absent.
Point at a copy with `SIRNA_OT_SPS_TABLE=...`.

### The threshold problem — stated, not buried

siDirect's published cutoff is **21.5 °C**, derived with **Freier 1986** parameters. We
use **Xia 1998**, which is better but puts Tm on a *different scale*. Tm also moves with
strand concentration, which the paper does not pin down.

**So 21.5 does not transfer.** It is in `config/default.yaml` as a documented starting
point alongside `tm_threshold_provenance: published_freier_1986`. While that field says
`published_freier_1986`, the caveat is attached to every result the rule emits and lands
in the report artefact. Re-deriving the threshold on real data with stated uncertainty
is a Phase-3 deliverable; ranking does not need it and is unaffected.

---

## 2. POTS validated against siSPOTR's published values

Using the **real Phase 1 seed counts** from the full human transcriptome (GENCODE v50)
and the published POTS for the same three seeds:

| Guide | Our raw POTS | Published POTS | Implied scale factor |
|---|---|---|---|
| clean | 16,248.1 | 5.2 | 3,124.6 |
| median | 792,569.8 | 249.3 | 3,179.2 |
| promiscuous | 15,749,136.1 | 5,095.5 | 3,090.8 |

siSPOTR reports POTS on a normalised scale we have not identified. A normalisation is a
single multiplicative constant, so it cancels in ratios — and the ratios agree:

| Step | Ours | Published | Error |
|---|---|---|---|
| clean → median | 48.78× | 47.94× | **+1.75%** |
| median → promiscuous | 19.87× | 20.44× | **−2.78%** |

**Across a ~1000-fold range of off-target burden, one constant (≈3,131) reconciles all
three guides to within 2.8%.**

### Why this is a sharper result than it first appears

Phase 1 compared *unweighted* site counts and got 42× and 11.5× against published 48×
and 20× — errors of **−12%** and **−43%**. Applying the published weights cuts those to
**+1.8%** and **−2.8%**.

That improvement is only available if *both* the site typing and the weights are right.
The three guides have very different class mixes — the promiscuous guide is 8mer-heavy,
the clean guide 6mer-heavy — so an error in any single class weight or in the
8mer/7mer-m8/7mer-A1/6mer boundary would show up as a scale factor that drifts between
guides. It does not drift. Both tests are regression-locked.

**Still outstanding:** the percentile conversion. siSPOTR reports a percentile over all
16,384 seeds; building that distribution on our reference needs the seed route run for
every 7-mer (~9 s each, ≈41 CPU-hours). Worth caching once, but Phase 3 — the raw score
ranks perfectly well without it.

---

## 3. The batch-only negative control

The control that principle 2 makes mandatory. It is fitted on **experimental context
alone** — experiment, batch, cell system, dose band, timepoint, platform — and knows
nothing about the compound.

It is defended in three independent layers, because the failure is silent:

1. **Structural.** It reads only `Instance.context`. The guide sequence, site counts and
   `compound_id` are out of reach, not merely unused.
2. **Deny-list.** Feature names matching `guide`, `seed`, `tm`, `pots`, `mismatch`,
   `chemistry`, … are rejected at construction *and* at config load, so a careless
   pipeline cannot smuggle `guide_gc` in as "context".
3. **Leakage audit.** `audit_context_leakage` measures whether a context feature
   *determines* compound identity anyway. **One compound per plate makes `batch` a
   compound identifier under another name**, which neither of the first two layers can
   see. `fit(strict=True)` refuses in that case rather than producing an inflated floor
   that would wrongly condemn a good model.

`evaluate_all` **refuses to run** without a control present. Not a convention — an
exception.

---

## 4. The shared contract

| Piece | Where |
|---|---|
| Prediction unit `Instance` — (compound, transcript) | `baselines/base.py` |
| `Scorer` protocol — higher score always means higher risk | `baselines/base.py` |
| `MetricResult` — identical fields for baselines and models alike | `baselines/metrics.py` |
| Config-driven construction | `baselines/build.py` |

### Ties are handled explicitly, and this is the point

Two of the three baselines produce heavily tied scores by construction: the seed-Tm rule
gives one value per **compound**, the control one value per **batch cell**. Rank code
that breaks ties by input order reports an AUROC well above 0.5 for a scorer carrying no
information — and since real datasets are not row-shuffled, that error flatters.

If the control is flattered, the control is worthless. So ranks are averaged within tied
groups and every threshold sweep selects whole tied groups at once. A constant scorer
gets AUROC **exactly** 0.5 and retention **exactly** 1.0. Tested from three different
label orderings.

### The reported number is retention at fixed recall

AUROC is recorded, but §8's commercial number is **how much of the Level 1 candidate
list can be discarded while keeping a fixed fraction of true off-targets**. Retention
0.2 at recall 0.95 means a reviewer reads a fifth of the candidates and still sees 95%
of the real ones. Defaults: recall 0.90 / 0.95 / 0.99.

### Split discipline is enforced

`run_baseline_comparison` **raises** if a compound appears in both train and test.
Principle 1 as an exception, not a comment. It cannot check project-level leakage, which
needs metadata this layer does not see — that is the §6.3 validation harness.

---

## Status

| §4 requirement | State |
|---|---|
| 4.1 siDirect seed-Tm + ≥2 mismatches, threshold in config | **Done**, threshold flagged for re-derivation |
| 4.2 siSPOTR POTS, refittable weights | **Done and validated against published values** |
| 4.3 Batch-only control | **Done**, with leakage audit |
| Acceptance: all three score a held-out set, comparable metrics | **Done** (`test_baselines_config.py`) |

**174 tests pass.**

### What Phase 2 cannot do yet

**There are no real labels.** The acceptance criterion is met on synthetic held-out
sets, which proves the machinery, not the biology. The numbers in §2 above are
validation against published *predictions*, not against measured knockdown.

These baselines become meaningful the moment §5 produces labels — and the right order is
the §6.3 validation harness **before** the first learned model, so that the first number
anyone sees is already trustworthy.

### Deliberate deviation from the prompt's layout

`thermo.py` sits at the package root rather than under `features/`, because the Phase-2
baseline needs it before `features/` exists. The Phase-4 `features/thermo.py` will wrap
it rather than duplicate it — two copies of a parameter table would eventually disagree.
