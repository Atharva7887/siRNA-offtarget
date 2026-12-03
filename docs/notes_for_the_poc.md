# Notes for the sequence-only PoC

Independent cross-check from the enumeration pipeline (`sirna-offtarget`), built on the
same DeepRNAi dataset from the other direction: transcript-level enumeration, labels and
a validation harness rather than a compound-level model.

**Short version:** we reproduced your most important caveat independently, we have
numbers that back your label choice, and we found a ceiling that explains why nobody
gets high recall on this data. There are also two licence items worth swapping before
anything ships — neither is a problem today.

Nothing here needs you to change what you built. It is context, plus a few things you
can take off our shelf.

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

## 4. Two licence items — not blockers now, swap before anything ships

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

---

## 5. Things you can take off our shelf

| What | Where | Why you might want it |
|---|---|---|
| Clean-room POTS + seed Tm | `baselines/sispotr.py`, `baselines/sidirect.py`, `thermo.py` | Replaces the two items above |
| Validation harness | `validation/harness.py` | Project-disjoint splits, cluster-bootstrap CIs, mandatory batch-only control, power check. Refuses to emit a headline metric without a CI and a stated split type |
| Power check | `models/power.py` | Corrects the usual figure: demonstrating ρ≈0.45 needs **41** held-out compounds for 80% power, not 20–30. 20 gives 47%, 30 gives 66%. Your n=76 official test clears it |
| Four label strategies | `labels/` | Switchable with one config line, plus a sensitivity report |
| Recall ceiling | `labels/attributable.py` | The §3 numbers above |
| **RefSeq 110 3′ UTRs** | `sirna-ot extract --species human_refseq` | See below — this one may matter to you |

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

## 6. The workflow, end to end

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

.venv/Scripts/python -m pytest -q -m "not docker"   # 343 pass, 4 skip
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

### Timings, measured on a 16-core laptop

| Step | Cost | Notes |
|---|---|---|
| `fetch` (RefSeq 110) | ~2 min | 574 MiB, one-off |
| `extract` | 25 s | 177,816 transcripts → 129,484 UTRs, **zero** length disagreements |
| Seed enumeration | 27 s | 2,084,087 (guide, transcript) pairs |
| Near-match | 93 s | index build + 227 guides × 2 strands |
| `labels` (full dataset) | ~2 min | all four strategies + sensitivity report |
| `score` | 345 s | 1.8M instances, 100 cluster-bootstrap resamples |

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

## 7. The merge worth considering

**Run your model through our harness.** It would inherit project-disjoint splits,
cluster-bootstrap CIs, the mandatory batch-only control and the power check
automatically, with clean-room POTS and siDirect replacing the two encumbered features.
One change, and the validation story gets materially stronger in the place reviewers will
push hardest.

Your 9 features and our enumeration are complementary rather than competing: you answer
"rank these guides", we answer "which transcripts, and how much of the signal is even
attributable".

---

## 8. Two questions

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
