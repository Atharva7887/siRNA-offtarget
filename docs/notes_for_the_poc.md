# Notes for the sequence-only PoC

Independent cross-check from the enumeration pipeline (`sirna-offtarget`), built on the
same DeepRNAi dataset from the other direction: transcript-level enumeration, labels and
a validation harness rather than a compound-level model.

**Short version**

- We reproduced your most important caveat independently — on DeepRNAi the batch-only
  control is not beaten by a published rule. **But a fitted model does clear it**, by a
  wide margin (§1).
- We have numbers that back your label choice (§2).
- There is a hard ceiling on recall that explains why nobody gets high numbers on this
  data: ~66% of measured knockdown is not attributable to hybridisation at all (§3).
- We built and ablated a **target-accessibility** feature family. It contributes
  **+0.0014 AUROC** — nothing. If you were considering RNA structure features, read §4
  before spending the time.
- The two licence items are now **enforced in code**, not asserted in prose, and
  "deliverable-safe" is a computable property of a configuration (§5).

Nothing here needs you to change what you built. It is context, a correction or two we
owed you, and a few things you can take off our shelf.

### What this pipeline takes in and gives back

```mermaid
flowchart LR
    subgraph IN["Inputs"]
        I1["Guide strand<br/>21-23 nt, 5'-&gt;3'"]
        I2["Chemistry + format<br/>part of compound IDENTITY,<br/>not just a feature"]
        I3["RNA-seq DE table<br/>log2FC, padj, baseline TPM"]
        I4["Condition<br/>cell system, dose"]
    end

    subgraph PIPE["Pipeline"]
        P1["L1 - enumeration<br/>deterministic, no learning"]
        P2["L2 - labels<br/>4 strategies, 1 config line"]
        P3["Features<br/>120 columns, 3 ablatable families"]
        P4["Validation harness<br/>split / CI / control / power"]
        P1 --> P2 --> P3 --> P4
    end

    subgraph OUT["Outputs"]
        O1["Ranked candidate table<br/>per (compound, transcript)"]
        O2["Candidate reduction<br/>at a STATED recall"]
        O3["Metric + CI + split type<br/>(refuses to emit without all three)"]
        O4["Clearance report<br/>deliverable-safe: yes/no + blockers"]
    end

    I1 --> P1
    I2 --> P1
    I3 --> P2
    I4 --> P2
    P4 --> O1
    P4 --> O2
    P4 --> O3
    P4 --> O4
```

The asymmetry worth noting against your design: you take **a guide and nothing else**,
which is the right call for instant triage. We take the experiment too, which is why we
can put a confidence interval and a split type on every number — and why we cannot score
a guide we have no measurements for.

---

## 1. We independently reproduced your batch-only result

Your table reports batch-only reaching **ρ = 0.25 on the official split**, against your
model's **0.332 [0.109, 0.531]** — the interval straddles the control. You flagged that
split as "partly confounded".

We hit the same wall from a completely different angle. Scoring the published baselines
transcript-level through a project-disjoint split with cluster-bootstrap CIs:

| scorer | AUROC [95% CI] |
|---|---|
| `sispotr_pots` | 0.631 [0.540, 0.722] |
| **`batch_only_control`** | **0.661 [0.500, 0.723]** |
| `sidirect_seed_tm` | 0.536 [0.415, 0.720] |

Different metric, different unit, different label — **the control's point estimate is
higher than the mechanistic score's, and the intervals overlap almost completely.** Two
analyses, one verdict. This is the number a reviewer will go for, so it is worth owning
rather than defending.

### Why it happens — and why it is worse on your *best* split

This is the counterintuitive part, and your own numbers show it. Your batch-only control
scores **−0.042 on seed-family CV** but **0.25 on the official split**. The control gets
*better* as the split gets stricter. That is not noise:

- The official split is **target-disjoint**. We checked: train is EIF1AX, INHBE, NCL,
  SULT1A4, TRUB1; test is APOC1, EDEM2, SLC29A1, ZHX2. No overlap.
- Your seed-family CV holds out seed families but lets train and test **share target
  genes**, so they share the same assay structure — and batch-only has nothing to
  exploit.
- Once targets are disjoint, project-level experimental differences line up with the
  split, and a context-only model can read them.

So project-level confounding is exactly what a project-disjoint split *exposes*, and a
weaker split hides it. Your 0.25 is the honest number, not the 0.03.

One more thing we measured that bears on this: of the six context features our
batch-only control is configured with, **DeepRNAi supplies a real value for exactly
one** — cell line. Dose, timepoint and platform are constant `<unrecorded>`; experiment
and batch are absent entirely. So the control is reading essentially "HepG2 or Huh7",
and HepG2/Huh7 down-rates differ enough for that alone to score 0.25–0.66. A control
with one bit of information should not be competitive. That it is, is the finding.

### The update since we first wrote this: a fitted model *does* clear the floor

Everything above compares a **published rule** against the control. We have since fitted
an actual model — L2 logistic regression over 120 feature columns, refitted inside every
project-disjoint fold — and the picture changes:

| scorer | AUROC, project-disjoint, 4-fold |
|---|---|
| **fitted model** (sequence + site presence + accessibility) | **0.7345** |
| seed-site presence alone | 0.7108 |
| sequence alone | 0.5839 |
| **batch-only control** | **0.5033** |

The control collapses to **0.5033** here and the model clears it by ~0.23 AUROC. That
within-run comparison is fair in the way that matters: identical rows, identical folds,
identical splits, with every fitted scorer refitted on `split.train` only and
standardisation statistics never seeing the test rows.

What we should **not** do — and what we initially wrote — is set 0.7345-vs-0.5033 directly
against the earlier 0.631-vs-0.661 as though one superseded the other. They are different
evaluations: a single project-disjoint holdout over all 1,829,111 rows and 240 compounds
scoring a *fixed published rule*, versus 4-fold CV over a 209,850-row, 27-compound
subsample scoring a *fitted model*, at different prevalence. So:

- **Within its own fair run, a fitted model clears its floor decisively.** Solid.
- **A published rule did not clear its floor** in a different, larger evaluation. Also
  solid.
- "Fitting is what made the difference" is the natural reading, but it is **not
  established** by these two runs — too much changed between them.

Either way it is an argument for your approach rather than against it. And note the
control's own number moved from 0.661 to 0.503 across the two. On 9 projects at 20%
power, a control can look like almost anything.

---

## 2. Your label choice is right, and here is the evidence

You rejected "total damage" because it mostly counts how many sites a seed has. We built
four label strategies behind one interface and compared them directly on all 240 siRNAs
(251 compound×condition units):

| | Spearman ρ | top-20 shortlist overlap |
|---|---|---|
| DE-count vs **seed-enrichment** | **−0.145** | **0 / 20** |
| DE-count vs transcript-level | +0.991 | 19 / 20 |

They are not two views of one quantity. They rank compounds **independently** and share
not one compound in the top 20. Two units make it concrete (HepG2):

| compound | transcripts down | seed odds ratio |
|---|---|---|
| SIDP492 | **2,031** | 1.17 |
| SIDP1173 | 66 | **24.0** |

SIDP492 is cytotoxicity, not hybridisation. A total-damage label ranks it worst and
SIDP1173 as cleaner than average; a mechanism-specific label does the opposite. Your
potency target (median seed-gene log2FC minus background) is the same instinct as our
`seed_enrichment` strategy, and it is the right one.

---

## 3. The recall ceiling — the answer when someone asks "why not 90%?"

We measured how much of the measured knockdown **any** hybridisation-based model could
explain, using only rates (risk ratio → attributable fraction → population attributable
fraction), never attributing individual transcripts — so it stays non-circular:

| evidence | risk ratio | **recall ceiling** [95% CI] |
|---|---|---|
| canonical seed site | 2.85 | **32.9%** [26.1%, 40.0%] |
| near-match, guide strand | 2.74 | 2.1% [1.3%, 2.9%] |
| **seed OR near-match** | 2.88 | **34.1%** [27.5%, 41.3%] |

**~66% of measured down-calls are not attributable to any hybridisation evidence we can
compute.** We ran the full near-perfect-match search (bowtie2, exhaustive, both strands,
53,701 sites) specifically to test whether non-canonical hybridisation was the missing
piece. It is a real effect — transcripts with a guide-strand near-match fall at 6.73%
against a 2.48% background, a *higher* per-pair rate than seed sites — but it covers
1.2% of pairs, so it moves the ceiling by 1.2 points. It is not the explanation.

**Why this matters to you:** your potency label largely sidesteps this, because it never
asks the model to explain non-hybridisation DE — which is another argument for your
design. But when someone asks why rank correlation sits around 0.3 rather than 0.7, this
is the answer, with a number attached: most of the measured signal is not the thing being
modelled.

For completeness, what the deterministic enumeration alone achieves at reachable targets:
28.2× candidate reduction at 10% recall, 14.1× at 20%, 7.4× at the 33% ceiling, 3.8× at
50%, 1.1× (nothing) at 90%.

---

## 4. We built RNA-structure features and ablated them. They add nothing.

If structure features are on your roadmap, this section is the one that saves you time.

The hypothesis is clean and plausible: **a seed site in a structurally occluded 3' UTR
region should not repress**, so target accessibility ought to separate the seed sites
that fired from the ones that did not. We built it properly — ViennaRNA `RNAplfold`
(`-W 80 -L 40 -u 15 --noLP`) in a sha256-pinned container, an 18-minute precompute over
9,122 transcripts producing 3,485,228 cached unpaired-probability values — and then
ablated it.

### How the ablation is constructed

```mermaid
flowchart TB
    subgraph FAM["120 feature columns, 3 ablatable families"]
        F1["sequence - 112 cols<br/>21x4 positional one-hot,<br/>1+2-mer composition, 8 summaries"]
        F2["site_presence - 3 cols<br/>n_sites_scored, present, unfolded"]
        F3["accessibility - 5 cols<br/>site_acc max/mean,<br/>u1/u8/u15 max"]
    end

    FAM --> V["8 scorer variants"]
    V --> A["all"]
    V --> B["without_X - drop one family"]
    V --> C["only_X - keep one family"]
    V --> D["batch_only - mandatory floor"]

    A --> T["THE TEST:<br/>all vs without_accessibility<br/>= what openness adds<br/>GIVEN a site is there"]
    B --> T
```

**That split is load-bearing, and getting it wrong cost us two runs.** The first two
ablations put presence and accessibility in one family called "structure". `struct_present`
then carried the largest weight by far, and the ablation happily credited *openness* with
the *seed's* work — re-measuring a signal already quantified independently at RR 2.85.
Only `all` vs `without_accessibility` answers the actual question, because both arms
contain the presence columns.

### The result

| scorer | AUROC, project-disjoint |
|---|---|
| `all` | 0.7345 |
| `without_accessibility` | 0.7331 |
| `without_site_presence` | 0.7240 |
| `without_sequence` | 0.7135 |
| `batch_only` | 0.5033 |

**Accessibility contributes +0.0014 AUROC** — on a 0.7345 baseline, a **0.2% relative**
change. Treat that as negligible on its face rather than as a tested null: the 0.1372
figure often quoted beside it is the mean per-fold CI width of the `all` scorer's AUROC
*level*, not an interval on the *delta*, so comparing the two is a heuristic and not a
significance test. (The same heuristic would have called the 72× larger +0.1024 delta
from our earlier, confounded run "indistinguishable from zero" as well — which is part
of why we stopped trusting it.)

The honest two-part statement: **the effect is tiny in absolute size**, and **the design
cannot resolve small effects either way** — our own harness flags the run UNDERPOWERED
(9 held-out projects, 20% power for ρ=0.45, 41 needed). No single family's contribution
is separable at this sample size.

Two caveats we would want applied to our own numbers:

- **`only_accessibility` reads 0.7116 — do not take that at face value.** When a
  transcript has no seed site, the accessibility columns are zero-filled, so "all zeros"
  encodes "no site". The accessibility-only family therefore still carries presence
  through its fill, which is why it lands within 0.001 of `only_site_presence` (0.7108).
  The headline `all` vs `without_accessibility` test is unaffected — both arms contain
  presence — but the solo number is not a clean measure of openness.
- **`struct_site_acc_mean` carries a negative weight** (−0.064) where the mechanistic
  hypothesis predicts positive. The feature is doing *something*; it is not obviously
  doing what the hypothesis says.

### Why this is good news for the licence problem

ViennaRNA is the research-only component in our register. We had recorded EternaFold
(BSD-3) as the clean replacement for shipping — and that turns out to be **wrong**, which
we owe you as a correction: EternaFold's documented interface computes only **global**
partition functions and base-pair probabilities. There is no `-W`/`-L`/`-u` equivalent,
no windowed mode, no `_lunp` output. Our 3' UTRs average ~1,900 nt and reach 74,707, where
global folding is both expensive and biologically wrong. "Swap EternaFold in before
shipping" is a rewrite, not adapter work.

Since accessibility buys nothing measurable, that problem evaporates — we can drop the
family and the licence exposure together. **If you were planning structure features,
this is the trade: 18 minutes of folding and a research-only dependency, for +0.0014
AUROC.**

---

## 5. The licence items — now enforced in code

Our register (`third_party/LICENCES.md`) records clearance decisions for the commercial
path. Both items below are **distribution-triggered**, so using them for research and
testing right now is fine; the obligation appears only when something is conveyed to a
client.

1. **`pots_log_rc`** — your top feature at 35% of model decisions — is a lookup into the
   **siSPOTR POTS table**. siSPOTR is GPL-3 and the table is a repo artefact our register
   marks *"validate against, never ship"*.
2. **siDirect seed-Tm, "ported to Python, verified against the Perl".** siDirect states
   **no licence anywhere** (the paper's availability section only says "contact
   license@RNAi.jp"), so our register requires **clean-room reimplementation from the
   paper**. A port verified against the source is the opposite of clean-room.

**Both already have drop-in clean replacements in this repo**, built in Phase 2 for
exactly this reason:

- Our POTS reimplementation matches published inter-guide ratios to **+1.8% / −2.8%**
  across a ~1000-fold range (`src/sirna_ot/baselines/sispotr.py`).
- Our thermodynamics reproduces the siSPOTR SPS table **exactly** — 16,384/16,384 rows,
  max error 0.000000 kcal/mol — validated by path, with the table never committed
  (`src/sirna_ot/thermo.py`).

Swapping those two features changes your numbers very little and removes the exposure
entirely.

### The part that is new: it is now a computable property, not a promise

We considered keeping a separate "commercial" branch. We did not, for a reason worth
passing on: **a branch is a convention no test can check**, and separating source does
not separate artefacts. Model weights fitted on features a research-only tool computed
are themselves derived from that tool, so copying "just the weights" across a branch
boundary carries the contamination silently and invisibly.

Instead, clearance is assessed on the **loaded configuration**, which is what actually
determines what an artefact depended on:

```mermaid
flowchart TB
    CFG["load_config(mode)"] --> G1{"Gate 1 - DECLARATION<br/>compliance.research_only_enabled"}
    G1 -->|"mode_client pins phase: deliverable<br/>+ a research-only name declared"| X1["ClearanceError<br/>raised before any code runs"]
    G1 -->|"clean"| G2{"Gate 2 - USE<br/>require_component() at the call site"}
    G2 -->|"component used but not declared"| X2["ClearanceError"]
    G2 -->|"declared"| RUN["run proceeds"]
    RUN --> REP["clearance(config)<br/>-&gt; deliverable_safe: bool<br/>+ blockers + named clean replacement"]

    style X1 fill:#7f1d1d,color:#fff
    style X2 fill:#7f1d1d,color:#fff
```

Two gates, because one is trivially bypassed. `config/mode_client.yaml` pins
`phase: deliverable` with an empty allow-list, and a test asserts on every run of the
suite that the shipped configuration is clean. Unknown component names are *rejected* at
declaration rather than ignored, so a typo cannot silently disable the guard.

Our ablation script declares `research_only_enabled: ["viennarna"]` explicitly — so the
gate is exercised in anger, not only in tests.

**Three honest limits**, since you may want to copy the pattern rather than the code:

- `ClearanceError` subclasses `RuntimeError`, not `ValueError`, so it escapes a
  `load_config()` wrapped in `except ValidationError`. Two failure modes in the same
  config block have different exception hierarchies.
- The typo guard is asymmetric: Gate 1 rejects unknown names, Gate 2 silently passes
  them. `require_component(config, "viennrna")` does not raise.
- Config is not a security boundary, and the code says so. Overriding client mode back to
  `phase: research` is possible — the defence is that it is an explicit, reviewable act,
  not that it is impossible.

---

## 6. Things you can take off our shelf

| What | Where | Why you might want it |
|---|---|---|
| Clean-room POTS + seed Tm | `baselines/sispotr.py`, `baselines/sidirect.py`, `thermo.py` | Replaces the two items above |
| Validation harness | `validation/harness.py` | Project-disjoint splits, cluster-bootstrap CIs, mandatory batch-only control, power check. Refuses to emit a headline metric without a CI and a stated split type |
| Power check | `models/power.py` | Corrects the usual figure: demonstrating ρ≈0.45 needs **41** held-out compounds for 80% power, not 20–30. 20 gives 47%, 30 gives 66%. Your n=76 official test clears it |
| Four label strategies | `labels/` | Switchable with one config line, plus a sensitivity report |
| Recall ceiling | `labels/attributable.py` | The §3 numbers above. Risk ratio → attributable fraction → the bound on achievable recall, from rates only, so it never attributes an individual transcript |
| Feature framework | `features/base.py` | `FeatureSet.ablations()` and `.solos()` make "which family carries signal" one call. Families may not share a column name — ablating one would otherwise leave the column in place and measure nothing |
| Accessibility cache | `features/accessibility.py`, `scripts/precompute_accessibility.py` | If you do want to try structure despite §4: pinned RNAplfold, batched, cached to TSV |
| Clearance enforcement | `compliance.py` | The §5 two-gate pattern, 29 tests |
| **RefSeq 110 3′ UTRs** | `sirna-ot extract --species human_refseq` | See below — this one may matter to you |

### Every number we can currently defend, in one place

Useful if you are citing us, or checking whether a figure you remember is still current.

| Number | Value | Measured on | Caveat |
|---|---|---|---|
| Fitted model AUROC | **0.7345** | project-disjoint, 4 folds, 209,850 rows / 27 compounds | underpowered; CI width 0.1372 |
| Batch-only control (same run) | 0.5033 | ″ | the floor the model clears |
| POTS AUROC | 0.631 [0.540, 0.722] | project-disjoint, 1,829,111 rows | control 0.661 — **not** beaten |
| Accessibility contribution | **+0.0014** | ″ | indistinguishable from zero |
| Recall ceiling, seed | **32.9%** [26.1, 40.0] | all rows | the bound on any seed-only predictor |
| Recall ceiling, seed + near-match | 34.1% [27.5, 41.3] | all rows | near-match adds 1.2 points |
| POTS candidate reduction @10% recall | 28.2× | all rows, fixed rule | **in-sample, no split** |
| Fitted model reduction @10% recall | 62.9× | **209,850-row subsample**, held-out | ⚠ not comparable to the row above |
| Seed-presence-only reduction @10% recall | 21.8× | same subsample as 62.9× | **this** is the fair comparison |
| Seed route vs DeepRNAi annotation | 0 misses / 289,748 pairs | — | differences are precedence only |
| Tests | 408 pass, 4 skip | — | — |

**On the two reduction numbers:** our fitted model's 62.9× and POTS's 28.2× look like a
2.2× improvement and are **not comparable**, in two independent ways. The 62.9× is the
mean of four *held-out* project-disjoint test folds over a 209,850-row subsample (27 whole
compounds, 11.5% of the data, 2.01% prevalence). The 28.2× is a single *in-sample* global
ranking by a fixed rule over all 1,829,111 rows at 2.53% prevalence, with no train/test
split at all. Different populations, and one is held out while the other is not.

Within the ablation run, on identical rows and folds, seed-presence-only gives **21.8×**
and the full model **62.9×**. That ~2.9× is the defensible gain from adding features.

### The RefSeq point, if you ever score per transcript

DeepRNAi's readouts are **NCBI RefSeq v110** accessions. If you map them onto GENCODE,
only 8,474 of 9,189 map at all, and **just 7,487 (81.5%) carry a byte-identical 3′ UTR** —
215 mapped pairs share under half their 7-mer seed sites, and the 703 `XM_` accessions
have no GENCODE counterpart in principle. Taking RefSeq 110 directly resolves **9,181 of
9,189 (99.91%)**. We cached it; the extraction is 25 seconds.

Also worth knowing: our seed route agrees with DeepRNAi's own `best_match_type` column
with **zero misses** across 289,748 pairs. The only differences are their precedence
convention (a near-perfect match outranking a coexisting seed site) — useful if you ever
need to defend seed calls.

---

## 7. The workflow, end to end

Everything below runs on a laptop. The only external dependency is Docker, for the
digest-pinned bowtie2 container; there is no GPU step and the compute pod is not needed.

```mermaid
flowchart TB
    subgraph REF["Reference — one-off, cached"]
        R1["sirna-ot fetch --species human_refseq<br/>RefSeq 110, md5-verified, 574 MiB"]
        R2["sirna-ot extract --species human_refseq<br/>CDS spans from the GenBank flat file<br/>129,484 3' UTRs"]
        R1 --> R2
    end

    subgraph L1["Level 1 — deterministic enumeration, no learning"]
        E1["Seed route<br/>227 guides x 9,181 UTRs<br/>2,084,087 pairs"]
        E2["Near-match route<br/>bowtie2 --nofw, exhaustive, both strands<br/>53,701 sites"]
    end

    subgraph L2["Level 2 — labels"]
        D1["DeepRNAi<br/>1,844,382 rows, 240 siRNAs"]
        D2["labels.strategy, one config line:<br/>de_count | seed_enrichment<br/>binary | transcript_level"]
        D1 --> D2
    end

    R2 --> E1
    R2 --> E2
    E1 --> SC["sirna-ot score<br/>validation harness"]
    E2 --> SC
    D2 --> SC

    SC --> O1["Project-disjoint AUROC + bootstrap CI"]
    SC --> O2["Candidate reduction at fixed recall"]
    SC --> O3["Batch-only control, mandatory"]
    SC --> O4["Power check"]
```

### Setup

```bash
git clone https://github.com/Atharva7887/siRNA-offtarget.git
cd siRNA-offtarget
uv venv --python 3.11
uv pip install -e ".[dev]"

.venv/Scripts/python -m pytest -q -m "not docker"   # 408 pass, 4 skip
.venv/Scripts/python -m sirna_ot.cli doctor         # checks the aligner container
```

### Reference data — once, then cached

```bash
sirna-ot fetch   --species human_refseq
sirna-ot extract --species human_refseq
```

`fetch` is pinned to
`.../annotation_releases/9606/110/GCF_000001405.40_GRCh38.p14/` and md5-verifies both
files. Nothing in this repo resolves to "latest" — the config validator rejects the
string outright. Note the annotation release number alone is **not** a pin, since the
same release is published under several assembly accessions, so `refseq_accession` and
`taxon_id` are required.

### Labels and the sensitivity report

```bash
sirna-ot labels --split test --report reports/labels_sensitivity.json
```

Runs all four strategies and reports how far the conclusions move between them — the
ρ = −0.145 / 0-of-20 comparison in §2 comes straight out of this. Switching the strategy
used downstream is one line of `config/default.yaml`:

```yaml
labels:
  strategy: seed_enrichment    # de_count | seed_enrichment | binary | transcript_level
```

### Scoring against measured knockdown

```bash
sirna-ot score --label-strategy transcript_level --splits project,compound --folds 1 --resamples 100 --with-near-match --report reports/baseline_scores.json
```

`--with-near-match` runs the bowtie2 route and supplies mismatch geometry. Without it,
siDirect's full rule degenerates: its score is `1000 × (specificity-window mismatches) +
Tm`, so with no geometry the first term is 0 and `sidirect_full` becomes
`sidirect_seed_tm` under a second name. The harness emits that as a warning rather than
letting two identical rows look like corroboration — worth knowing if you ever wire
siDirect in.

### Features and the ablation (Phase 4)

Accessibility is **cached, not computed on the fly** — one RNAplfold pass, then every
feature-time lookup reads it by key:

```mermaid
flowchart LR
    U["3' UTRs with >=1 seed site<br/>9,122 transcripts, 15.1 Mnt"]
      --> R["RNAplfold -W 80 -L 40 -u 15 --noLP<br/>sha256-pinned container, batched x150<br/>18.4 min"]
    R --> T["data/work/accessibility.tsv<br/>transcript_id | end_1based | length | unpaired<br/>3,485,228 rows, 101.9 MB"]
    T --> L["AccessibilityLookup<br/>keyed on (transcript, site.end, length)"]
    L --> M["feature matrix<br/>209,850 x 120 in 40.7 s"]
```

```bash
python scripts/precompute_accessibility.py          # 18 min, writes the TSV above
python scripts/ablate_structure.py   --accessibility data/work/accessibility.tsv   --max-rows 200000 --folds 4 --resamples 200   --splits project,compound   --out reports/ablation_structure_split.json       # ~33 min
```

`--max-rows` subsamples **whole compounds**, project-stratified, never individual rows —
rows are not samples. `--recall-targets` defaults to `0.10,0.20,0.33,0.50` rather than the
repo-wide 0.90/0.95/0.99, because §3's ceiling puts retention at 90% recall near 1.0 where
it carries no information.

**The one coordinate rule**, if you reproduce any of this: RNAplfold's `_lunp` row *i*,
column *l* is P(the *l* nucleotides **ending at** *i* are unpaired). `SeedSite`
coordinates are 1-based inclusive, so a site's accessibility sits at row `site.end`
exactly — **no `+1`**. We had that wrong initially, and it was silent for the worst
possible reason: the same `+1` was applied on both the write and the read side, so every
key resolved and nothing errored. Every value simply described a window one base 3′ of the
real site, which at context length 1 is a different nucleotide entirely. The fix cost an
18-minute refold, and the regression tests now assert against the planted *site* rather
than against the other half of the code.

### Timings, measured on a 16-core laptop

| Step | Cost | Notes |
|---|---|---|
| `fetch` (RefSeq 110) | ~2 min | 574 MiB, one-off |
| `extract` | 25 s | 177,816 transcripts → 129,484 UTRs, **zero** length disagreements |
| Seed enumeration | 27 s | 2,084,087 (guide, transcript) pairs |
| Near-match | 93 s | index build + 227 guides × 2 strands |
| `labels` (full dataset) | ~2 min | all four strategies + sensitivity report |
| `score` | 345 s | 1.8M instances, 100 cluster-bootstrap resamples |
| `precompute_accessibility.py` | 18.4 min | 9,122 transcripts → 3.49M values |
| `ablate_structure.py` | 33 min | 8 scorers × 4 folds × 2 split types |

One cost warning, since it bit us: the **cluster bootstrap dominates everything** at this
scale. A metric costs ~1.1 s at 600k rows, so 3 folds × 2 splits × 4 scorers × 5 metrics
× 200 resamples is ~6.7 hours. A single project-disjoint holdout at 100 resamples gives
the same headline in 345 s. Measure before launching.

### A note on licence tracks

Two paths are kept deliberately separate. The **research path** may use
non-commercial/research-licensed components; the **ship path** may not. The register in
`third_party/LICENCES.md` records which state each component is in, and the Mode A/Mode B
config split is where that gets enforced. If you reuse anything from here, that
distinction is the thing to carry across.

---

## 8. The merge worth considering

**Run your model through our harness.** It would inherit project-disjoint splits,
cluster-bootstrap CIs, the mandatory batch-only control and the power check
automatically, with clean-room POTS and siDirect replacing the two encumbered features.
One change, and the validation story gets materially stronger in the place reviewers will
push hardest.

Your 9 features and our enumeration are complementary rather than competing: you answer
"rank these guides", we answer "which transcripts, and how much of the signal is even
attributable".

---

## 9. Two questions

1. **How are seed-matched genes defined in your label?** If it is SeedMatchR, we have it
   installed and verified, and we found two things that silently change results: it
   reverse-complements the guide internally (do not pre-complement), and it **drops
   zero-hit sequences from range output**, so a naive join loses exactly the negatives an
   enrichment label needs.
2. **Your chemistry demo** (PIK3CB, Unmodified −0.156 / Amide3 −0.051 / GNA7 −0.070) is
   the Egli–Manoharan case measured, and it is the best chemistry evidence either of us
   has. Is the siRNA-Features-derived table shareable? Our compound schema already keys
   identity on (sequence, chemistry, format) and **refuses to load** same-sequence,
   different-outcome records with no chemistry recorded — we would like to test it
   against your three-chemistry case.

---

*All numbers here are reproducible from this repo; see `docs/recall_ceiling.md`,
`docs/phase3_labels.md` and `docs/phase3_5_refseq_scoring.md`. DeepRNAi is CC BY 4.0
(Masse et al., bioRxiv 2026, doi:10.64898/2026.11.12.766311).*
