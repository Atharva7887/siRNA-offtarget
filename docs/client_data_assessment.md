# Client data design — assessment

Received 2026-12-03. Assessed against the §6.3 harness and the §5 label requirements
**before** the data arrives, so the design can still change.

## The design as stated

Five projects. Each project is, on average, one of:

| design | distinct siRNAs | replication | dose levels |
|---|---|---|---|
| A | 40 | singlicate | 1 |
| B | 20 | duplicate | 1 |
| C | 10 | duplicate | 2 |

Delivered as **processed** count matrices and differential-expression results, with
project-, sample- and compound-level metadata. No raw RNA-seq.

---

## 1. The binding constraint is **five projects**, not the siRNA count

**Our own harness will refuse to emit a project-disjoint headline metric on this data,
and it is right to.**

§6.3 requires every headline metric to carry a confidence interval. CIs are produced by
a *cluster* bootstrap that resamples whole projects. Leave-one-project-out gives each
test fold exactly **one** project, and `cluster_bootstrap` returns no interval below two
groups — deliberately, because a single group would yield a zero-width interval that
reads as perfect precision. `HeadlineMetric` then refuses construction and the metric is
dropped rather than reported bare.

The power arithmetic says the same thing without reference to our code:

| projects held out | power at ρ=0.45 |
|---|---|
| 1 | ~0% |
| 2 | ~0% |
| 3 | ~0% |

**With 5 projects the smallest rank correlation detectable at 80% power is ρ = 0.97.**
Nothing of scientific interest is detectable at project level. 41 projects would be
needed for 80% power at ρ=0.45.

### What this means in practice

We can honestly demonstrate **compound-level** generalisation. We cannot demonstrate
**project-level** generalisation, and should not claim it. Project-disjoint results can
still be *shown* — as five leave-one-project-out point estimates with their spread — but
labelled as a stress test, not as a headline metric with a CI.

**This is the single highest-value thing to change: more projects.** Five more projects
of 10 compounds each would be worth more than one project of 200.

## 2. Compound-level power depends entirely on which design is used

Distinct siRNAs across all five projects: **200** (all design A), **100** (all B), or
**50** (all C).

| held-out compounds | power at ρ=0.45 |
|---|---|
| 13 | 30% |
| 20 | 47% |
| 25 | 57% |
| **40** | **79%** |
| 50 | 88% |

So design A (200 compounds) supports a properly powered compound-level claim; design C
(50 compounds) does not.

### The trade-off to decide deliberately

Design C is the only one with **dose**, and §5 is explicit that off-target burden is
steeply dose-dependent and must be conditioned on, not averaged away. But C costs **4×**
in compound count.

A mixed design is better than a uniform one: a minority of projects using C to give dose
structure, the majority using A for compound count. **But see §4 — if dose appears in
only some projects, it partially identifies the project.**

## 3. The metadata is genuinely good news, and it raises the bar

On DeepRNAi the batch-only control had exactly **one** real feature (cell line) and
still reached AUROC 0.50–0.66. The client is offering experiment, batch (sequencing run
or plate), cell system, dose, timepoint, platform, transfection method **and QC
metrics**.

**The control will be much stronger, so the bar a model must clear is much higher.**
That is correct and is the honest bar — but it should be expected rather than discovered.

Two specific wins:

- **QC metrics (read counts, alignment rate, duplication) give the detection-power
  correction §5 requires** directly. Highly expressed transcripts are easier to call as
  changed, so a naive DE count partly measures library depth; read counts let us
  condition on it instead of hoping.
- **Chemical modifications are supplied.** Our compound schema already keys identity on
  (sequence, chemistry, format) and refuses to load same-sequence/different-outcome
  records with no chemistry recorded. That guard stops being hypothetical.

## 4. Four risks, in order of how much they would cost

### 4.1 Cell line is project-level — it may *be* the project

"Cell line or model system" is listed as **project-level** metadata. If each project uses
a different cell system, then `cell_system` determines project identity, and our
`audit_context_leakage` will return 1.0 for it. `BatchOnlyControl.fit(strict=True)` then
**raises**, because a control that has memorised the project is not a control.

This is a predictable, concrete failure. **Ask now:** do the five projects share cell
systems, or is each distinct? If each is distinct, `cell_system` must be dropped from
the control (and the decision recorded), or the control will report an inflated floor
and wrongly condemn a good model.

The same applies to **dose** if only design-C projects record it: `dose_band` would be
`<unrecorded>` elsewhere and would partially identify the project.

### 4.2 Reference annotation is also project-level

If the five projects were processed against **different annotation versions**, transcript
identifiers are not comparable across them. We have measured this cost concretely: when
mapping RefSeq v110 readouts onto GENCODE, only **81.5%** carried a byte-identical
3′ UTR and 703 `XM_` accessions had no counterpart even in principle.

**Ask now:** are all five projects on one genome build *and* one annotation release? If
not, harmonisation is required and its cost must be reported, not absorbed silently.

### 4.3 DE results arrive pre-computed

§5 is explicit that label decisions must be explicit and configurable, "never inherited
silently from whatever a pipeline emitted." Their DE results embed their fold-change and
FDR thresholds, their dispersion model and their filtering.

Mitigation is available and should be used: **we also receive count matrices**, so we can
re-derive DE under our own stated thresholds and run the supplied results as a
sensitivity arm. `labels/sensitivity.py` already reports how conclusions move across
label choices; this is the same machinery pointed at an upstream decision.

### 4.4 Singlicates have no within-condition replication

Design A's 40 singlicate siRNAs give no estimate of technical variance, so every DE call
rests on the pipeline's dispersion model borrowed across genes. That is a real increase
in label noise and it lands precisely where design A is otherwise strongest.

Note also that §5's distinction between *combining true replicates within one condition*
and *averaging across conditions* is moot for design A — there is nothing to combine.

---

## What to ask the client

1. **Can we have more projects?** Five is the binding constraint on every claim we can
   make. This outranks everything else below.
2. **Do the five projects share a cell system, or is each distinct?** (Determines
   whether the batch-only control can use `cell_system` at all.)
3. **One genome build and one annotation release across all five?** If not, which.
4. **Which of designs A/B/C will each project use?** Compound count and dose structure
   trade directly against one another.
5. **Will the DE results state their fold-change and FDR thresholds, dispersion model
   and independent-filtering settings?** We can re-derive from counts, but we need their
   settings to run the comparison.

## What this does not change

The pipeline needs no new engineering for any of this. Mode B is a config change (§0),
the label strategies are already switchable with a sensitivity report, the control
already audits its own features for leakage, and the harness already refuses to report
what the data cannot support. **The harness refusing to emit a project-disjoint CI on
five projects is the system working as designed, not a gap to close.**
