# Validation harness (§6.3)

Built **before the first model**, as §6.3 requires. **Date:** 2026-12-03.

The acceptance criterion — *"the harness refuses to emit a headline metric without a CI
and a stated split type"* — is enforced in `HeadlineMetric.__post_init__`. It is a
constructor, not a convention.

---

## 1. The power check contradicts the build prompt

§6.3 states that demonstrating ρ≈0.45 with a CI excluding zero needs roughly **20–30
held-out compounds from held-out projects**. Worked through with the Fisher
z-transformation and the Bonett–Wright correction for rank correlation:

| Held-out compounds | Power at ρ=0.45 |
|---|---|
| 20 | **47%** |
| 25 | 57% |
| 30 | **66%** |
| 41 | **80%** |
| 50 | 88% |

**20–30 compounds gives 47–66% power, not 80%.** The prompt's figure corresponds to the
sample size at which the estimate merely *tends* to clear zero — about 50% power at
n≈22 — which is a coin flip, not a demonstration.

This matters more than a factor of 1.5 in sample size suggests. An underpowered study
does not just fail to find a true effect: when it *does* reach significance, the
estimate is inflated, because only the luckiest samples clear the bar. **A small
held-out set returning an encouraging ρ is the case most likely to mislead.** So the
power check runs first and says so loudly, and `assess()` labels anything under 50%
power `UNDERPOWERED` with "Do not report a point estimate from this set as evidence."

Turned round, for when the sample size is fixed by what the client has:

| Held-out compounds | Smallest ρ detectable at 80% power |
|---|---|
| 20 | 0.62 |
| 30 | 0.52 |
| 40 | 0.45 |

**Recommend scoping engagements for ≥41 held-out compounds from held-out projects.**

---

## 2. Splits, in descending order of trust

| Type | Role |
|---|---|
| **project** | The headline. Compounds in one programme share target, chemistry series and sequence space. |
| **compound** | Reported alongside. Honest but optimistic relative to project. |
| **random_row** | **Diagnostic only.** Carried solely to quantify inflation; flagged in every artefact. |

`project_id` deliberately **does not default** to `compound_id`. Falling back would turn
a requested project split into a compound split without a word in the output, and
inflate the headline number. A missing `project_id` is an error.

Nested CV re-expresses inner-fold indices in the **original index space** — leaving them
relative to the training subset is a silent off-by-everything bug — and asserts that no
inner fold can see the outer test set.

---

## 3. Demonstration on known structure

No labels exist yet, so the harness cannot be shown to measure biology. It *can* be
shown to recover structure planted on purpose (`scripts/demo_validation.py`): 2,880 rows,
12 projects, 48 compounds, with (1) a real seed-driven signal, (2) a project-level
confound, (3) a plate effect.

### It caught a leak in its own first version

`run_validation` originally took pre-fitted scorers, so the batch-only control was
scored on folds containing its own training rows. Adding a `Fittable` protocol and
per-fold refitting moved the control's AUROC **0.645 → 0.556**. The 0.089 gap *was* the
leak — and it had been inflating the floor that every other scorer is judged against.

### Inflation appears exactly where theory says it should

AUROC, averaged over folds, relative to the project-disjoint number:

| Scorer | project | → compound | → random_row |
|---|---|---|---|
| `batch_only_control` (**fitted**) | 0.556 | +0.040 | **+0.084** |
| `sispotr_pots` (fixed rule) | 0.657 | −0.002 | −0.004 |
| `sidirect_seed_tm` (fixed rule) | 0.534 | −0.015 | −0.004 |

**Split-type inflation is a property of *fitted* scorers, not of fixed rules.** POTS
computes the same function whatever it is shown, so the split cannot flatter it. The
control learns, so a weaker split lets it memorise group identity — monotonically, in
the predicted direction.

This is worth keeping in view: it means the random-row inflation measured today is a
*floor*. Once a real model is fitted, the gap will be larger, not smaller.

### The control does its job

With a plate effect planted, on project-disjoint splits:

```
sispotr_pots:     AUROC 0.657 vs control 0.556 (+0.101). Clears the floor.
sidirect_seed_tm: AUROC 0.534 does NOT beat the control (0.556).
                  No evidence it has learned anything about the siRNA.
```

POTS clears the floor because a seed signal was planted and POTS reads seed sites. The
seed-Tm rule does not, because it is constant within a compound and cannot rank
transcripts. Both are the correct answers, which is the point of running it.

---

## 4. Other guarantees

**Cluster bootstrap.** CIs resample whole groups, never rows. A compound contributes
thousands of correlated rows; resampling rows produces an interval far too narrow —
worse than no interval, because it looks rigorous. With fewer than 2 groups it reports
*no* interval rather than a zero-width one.

**Held-out lockfile.** Opening records UTC time, actor, pipeline commit and a membership
fingerprint. A second open raises and names the first, including what the one look was
spent on. `release()` permits a genuinely new held-out set, but the fingerprint check
still blocks re-opening the old one, and the override stays in the record. Under ICH S13
the audit trail is as much the deliverable as the number.

**Calibration refuses nonsense.** POTS is an unbounded weighted count; the siDirect rule
returns degrees Celsius. An ECE on either would describe a unit mismatch, not a model
defect, so `reliability_diagram` rejects a score vector outside [0, 1] unless explicitly
told it has been transformed.

---

## Status

| §6.3 requirement | State |
|---|---|
| Project-disjoint headline, compound alongside, random-row to show inflation | **Done** |
| Nested cross-validation | **Done** |
| Held-out set touched once, enforced by lockfile | **Done** |
| Bootstrapped CIs at compound/project level | **Done** |
| Recall-constrained reporting (candidate reduction) | **Done** |
| Calibration / reliability diagrams | **Done** |
| `models/power.py` | **Done — and it corrects the prompt** |
| Acceptance: no headline metric without CI + split type | **Done** (`TestRefusalRule`) |

**241 tests pass.** What remains is the thing the harness was built to measure: labels.
