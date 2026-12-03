# HANDOFF — read this first

Continuity file for picking up this project in a new session. Updated **2026-12-03**.

> **If you are a fresh session:** read this file, then `README.md`, then — in order of
> usefulness — `docs/recall_ceiling.md` (the most decision-relevant result in the
> project), `docs/phase3_5_refseq_scoring.md`, `docs/phase3_labels.md`,
> `docs/validation_harness.md`, `docs/phase1_results.md`, `docs/phase2_baselines.md`.
> Do not re-derive decisions recorded in `third_party/LICENCES.md` — but **do** read
> §5.1 below, which changes how that register applies during the research phase.

> **Running tests from a git worktree needs `PYTHONPATH`.** The venv's editable install
> points at the main checkout, so a worktree otherwise silently tests the wrong source:
> ```bash
> PYTHONPATH=<worktree>/src C:/IndiskaAI/siRNA/sirna-offtarget/.venv/Scripts/python -m pytest -q -m "not docker"
> ```

## ⏳ IN FLIGHT  (updated 2026-12-03)

### 1. External CRISPRi signature -- ✅ RESEARCHED. It does NOT rescue §5.5. Nothing to run.

Answer recorded in §5.6. Short version: **no genome-scale HepG2 Perturb-seq exists**, so
the external route gives 2 of our 9 genes in the right cell line or 8 in the wrong one.
Do not spend the download.

### 2. Team briefing deck -- NOT STARTED

User asked for a **slide deck**, **mixed audience** (narrative + decisions up front,
technical detail later), covering: what we built, what the client has, what the client
wants, how to build it, steps, workflow, figures. Research is done (§5.3). Start with
`Artifact action="quickstart" intent="slides"`.

### 3. Connectors

**Claude Docs is the only connector actually linked.** Google Docs/Slides, Notion, Slack,
Atlassian, Box etc. expose only `authenticate` tools. Artifacts need no connector.

> **The pod is STOPPED and should stay stopped.** Everything since Phase 3 ran on the
> laptop; Docker 29.6.2 serves the pinned bowtie2 and RNAplfold containers locally.
> `/workspace/siRNA/env` survives a stop. **Endpoint rotates on restart; ask the user.**

---

## 1. What this project is

An in-house **hybridisation-dependent siRNA off-target prediction pipeline**. Client is
a **CDMO in RNA therapeutics**; their RNA-seq data is **not yet in hand**. This is the
engineering that must exist before it arrives.

Build spec: `C:\Users\INDISKAAI_LAPTOP_3\Downloads\BUILD_PROMPT_sirna_offtarget.md`
(§ references throughout the repo point at it).

| Level | Question | Status |
|---|---|---|
| L1 | Could the guide bind an unintended transcript? | Built. Deterministic, **not ML**. |
| L2 | Which transcripts measurably fall? | **What we predict.** Labels built (Phase 3); baselines scored on real knockdown (Phase 3.5). No model yet. |
| L3 | Does that change a pathway/phenotype? | Out of scope. |

### Five non-negotiable principles

1. Rows are not samples — splits at compound or **project** level, never random rows.
2. A **batch-only negative control** is mandatory in every evaluation.
3. Enumeration is deterministic, never dressed up as ML.
4. Everything versioned, byte-identical reproducible (ICH S13).
5. Licence-check every third-party component before it touches a commercial path.

---

## 2. Where things are

| What | Where |
|---|---|
| **This repo** | `C:\IndiskaAI\siRNA\sirna-offtarget` |
| Active branch | `claude/sirna-phase3-labels-e85114`, worktree at `.claude/worktrees/sirna-phase3-labels-e85114` |
| **GitHub remote** | `https://github.com/Atharva7887/siRNA-offtarget` — **PUBLIC**. `main` and the work branch are pushed. Nothing secret may be committed. |
| Legacy Java siSPOTR repo | `C:\IndiskaAI\siRNA\sispotr-project` — **reference only**, GPL |
| Local venv | `.venv` — **Python 3.11.15**. Do not delete. |
| Reference data cache | `data/cache/refdata/human/gencode-50/` (~900 MiB, re-downloadable) |
| RefSeq cache (dataset-scoped) | `data/cache/refdata/human_refseq/refseq-110/` (~574 MiB, md5-verified) |
| DeepRNAi dataset | `data/raw/deeprnai/` (68 MiB, CC BY 4.0) |
| bowtie2 index | `data/work/human/transcripts.*.bt2l` (2,167 MiB, ~25 min to rebuild) |
| Derived 3' UTRs (RefSeq) | `data/cache/refdata/human_refseq/refseq-110/derived/three_prime_utr.fa` (129,484 UTRs, 25 s to rebuild) |
| Cached enumeration | `data/work/deeprnai_readout_sites.pkl` (seed, 27 s) and `data/work/deeprnai_nearmatch.pkl` (near-match, 93 s) |
| Reports | `reports/` — label sensitivity, baseline scores, recall ceiling, reduction curve (git-ignored) |
| **Colleague's parallel PoC** | `C:\Users\INDISKAAI_LAPTOP_3\Downloads\README_siRNA_PoC.md` — see §9 |

```bash
cd C:/IndiskaAI/siRNA/sirna-offtarget
.venv/Scripts/python -m pytest -q -m "not docker"    # 408 pass, 4 skip
.venv/Scripts/python -m pytest -q                    # adds docker-dependent tests
```

**Correction to a figure this file once carried:** it claimed 241 passing tests. The
real count at 01d8c56 was **230**, verified by running it in the main checkout. Phases 3,
3.5 and the ceiling work bring it to **343 passing, 4 skipped**.

**Running the suite from a git worktree** needs the worktree's own `src` on the path,
because the venv's editable install points at the main checkout:

```bash
PYTHONPATH=<worktree>/src .venv/Scripts/python -m pytest -q -m "not docker"
```

Four `test_thermo.py` tests skip in a worktree (they locate the siSPOTR SPS table by a
path relative to the checkout); they pass in the main checkout.

**Git identity is set locally in this repo** (`git config --local`), because it is not
set globally and commits fail without it.

---

## 3. Phase status

| Phase | Spec | Status |
|---|---|---|
| 1 — Enumeration | §3 | ✅ **Done.** Validated on full human transcriptome. |
| 2 — Baselines | §4 | ✅ **Done.** POTS matches published values within 2.8%. |
| Validation harness | §6.3 | ✅ **Done.** Built before the first model, as required. |
| 3 — Labels | §5 | ✅ **Done.** Four strategies, one config line, sensitivity report. `docs/phase3_labels.md`. |
| 3.5 — RefSeq refdata + first scoring | §3.1, §4 | ✅ **Done.** Baselines scored on measured knockdown. `docs/phase3_5_refseq_scoring.md`. |
| 3.6 — Near-match + recall ceiling | §3.3 | ✅ **Done.** `docs/recall_ceiling.md`. The near-match route is built and run. |
| **4 — Features** | **§6.1** | ⬅ **NEXT**, starting with Structure/accessibility (now unblocked, §5.1). |
| 5 — Models | §6.2 | Blocked on features. |

### Headline results so far

- **Enumeration, full human transcriptome** (GENCODE v50): 382,428 transcripts,
  357,575 3′ UTRs. One-off reference cost ~25 min; **marginal ~4.3 min per compound**
  across both strands. Exhaustive `-a` near-match search **is viable** — that was Phase
  1's main open risk and it is closed.
- **Thermodynamics**: reproduces siSPOTR's 16,384-row SPS table **exactly**
  (max error 0.000000 kcal/mol).
- **POTS**: inter-guide ratios match published values to **+1.8% / −2.8%** across a
  ~1000-fold range. Unweighted counts were off by −12% / −43%, so this validates the
  weights *and* the site typing together.
- **Power check corrects the build prompt**: §6.3 says 20–30 held-out compounds
  demonstrate ρ≈0.45. Real figure is **41** for 80% power (20 gives 47%, 30 gives 66%).
  **Scope engagements for ≥41 held-out compounds from held-out projects.**
- **The 66% residual is NOT explained by downstream-of-target effects** — tested, not
  assumed. A leave-one-guide-out construction finds a real ~6 pp association (two
  constructions agree), but the within-target dose-response test that would make it
  biological comes back mixed (rho -0.42 to +0.30 across five targets, largest target
  null). In DeepRNAi target == project, so batch cannot be excluded. **See §5.5. Do not
  quote the 6 pp as biology.**
- **THE RECALL CEILING — the most decision-relevant number in the project.** Only
  **32.9% [26.1%, 40.0%]** of measured down-calls are attributable to a canonical seed
  site, and running the full near-match route raises that only to **34.1%**. Near-match
  is a real effect (risk ratio 2.74, down-rate 6.73% vs 2.48% background — *higher* per
  pair than a seed site) but covers just 1.2% of pairs, so it adds **1.2 percentage
  points**. **~66% of measured down-calls are not attributable to any hybridisation
  evidence we can compute.** See `docs/recall_ceiling.md`.
- **Within the ceiling the deterministic pipeline already has commercial value.**
  Candidate reduction: **28.2x at 10% recall, 14.1x at 20%, 7.4x at the 33% ceiling**,
  3.8x at 50%, and 1.1x (nothing) at 90%. No model involved.
- **So "true off-target" must be defined before the next acceptance criterion is set.**
  If it means *silenced through hybridisation*, we are on track. If it means *any
  transcript that measurably falls*, a 90%-recall criterion is unreachable by this
  approach and the residual is assay and biology, not model error. **Raise this with the
  client.**
- **Phase 3.5 — the baselines are now scored on measured knockdown, and the honest
  answer is sobering.** Project-disjoint holdout, transcript-level labels, 1,829,111
  instances: POTS AUROC **0.631 [0.540, 0.722]**, batch-only control **0.661
  [0.500, 0.723]**. **The control is not beaten** — its point estimate is higher and the
  CIs overlap almost entirely, so experimental structure alone (effectively just HepG2
  vs Huh7) explains as much as the mechanistic score here. Never quote POTS's 0.631
  without the control's 0.661 beside it.
- **Candidate reduction at 90% recall — "the commercial number" (§10) — is 1.000, i.e.
  none.** Not a tuning problem, arithmetic: **49.2% of all downregulated transcripts
  carry no canonical seed site**, so the highest recall reachable while discarding
  anything at all is **50.8%**. Below the ceiling the route does work: 50% recall needs
  keeping only **26.4%** of candidates, a 3.8x reduction.
- **That ceiling is a label problem before it is a feature problem.** A transcript counts
  as positive if it clears FC+FDR, and Phase 3 showed what that mostly contains
  (SIDP492: 2,031 transcripts down at a seed odds ratio of 1.17 — cytotoxicity). A
  hybridisation score is being asked to recover transcripts that did not fall by
  hybridisation. Fix the target before adding capacity.
- **Phase 3.5 — POTS's mechanism is nonetheless real and now independently confirmed.**
  Down-call rate by best site class, unfitted: none 1.70%, 6mer 3.02%, 7mer-A1 4.34%,
  7mer-m8 5.65%, 8mer 8.22% — the published weight order (3.6/6.6/7.7/14.6) reproduced
  by measured silencing. Any seed site at all is **2.82x**. Our seed route also agrees
  with DeepRNAi's own annotation with **zero misses** across 289,748 pairs.
- **Phase 3 — the label strategy changes the answer completely.** On DeepRNAi, DE-count
  and seed-enrichment rank the same 251 units at Spearman **ρ = −0.145** and share
  **0 of 20** shortlisted compounds (held-out split: ρ = −0.052, 0/20). SIDP492 silences
  **2,031** transcripts with a seed odds ratio of 1.17 — cytotoxicity, not hybridisation.
  SIDP1173 silences **66** with an odds ratio of **24**. Our features are hybridisation
  features, so a DE-count label would make the model predict something it cannot see.
  Independently reproduced with pandas to 4 s.f.
- **Chemistry is load-bearing in real data.** DeepRNAi has 240 siRNA ids on **227
  sequences**. SIDP1896 and SIDP1911 share a 23-mer, cell line and format, differing only
  in chemistry: one silences 74 transcripts, the other **0**. Across the six clean pairs,
  **756 / 43,304** shared (compound, transcript) pairs carry opposite labels from
  chemistry alone.
- **A §5 premise does not hold on DeepRNAi.** §5 says highly expressed transcripts are
  easier to call changed, so a naive count partly measures depth. Measured: the down-call
  rate runs **2.19% → 2.50%** across baseline-TPM deciles, a ratio of **1.14×**, and the
  log2FC s.d. is flat (0.263 → 0.258) — because the depositor floor-filtered at 5 TPM.
  What *is* present is the opposite confound: seed-match rate falls **30.1% → 15.0%**
  across the same deciles. Stratification is right, for the other reason.

---

## 4. The compute pod

> ⚠️ **Pod endpoints rotate every time the pod is restarted.** The user has already
> replaced the pod three times this session. Always ask for the current SSH line rather
> than reusing one from this file. The SSH key is `~/.ssh/id_ed25519` (not stored here).

**Current pod endpoint: ask the user.** It is deliberately not recorded here — this
repository is public, and a root SSH endpoint does not belong in it. The endpoint
rotates on every pod restart anyway, so any value written down is stale by the time
it is read. The key is `~/.ssh/id_ed25519`, which is not stored here either.
Costs **$1.287/hr** — tell the user to stop it when idle.

| | |
|---|---|
| CPU / RAM | 32 vCPU (AMD EPYC 9655), 755 GB usable |
| GPU | **None** |
| `/workspace` | "Genomics Pipeline" volume, 2.1 PB (540 TB free) |
| `/workspace-global` | "MD Sim" volume, 1.0 PB, mostly empty |
| Our directory | **`/workspace/siRNA/`** |
| System Python | 3.8.10 — **too old**, the pipeline needs 3.10+ (`dataclass(slots=True)`) |
| Pre-existing conda | **`/workspace/miniforge3/bin/conda` (26.9.4), with R 4.5.3** |

**Why the pod matters:** it carries **R** for SeedMatchR, and Phase 4 needs an
accessibility engine at scale. Phase 3 itself runs on the laptop.

**`/workspace/siRNA/env` now holds** python 3.11.18, R 4.5.3, bowtie2 2.5.5 and
**SeedMatchR 2.0.0** (MIT). Install note for a rebuild: `remotes::install_github` **fails**
on SeedMatchR — `remotes` 2.5.0 truncates the API-fetched `DESCRIPTION` by character
count rather than byte count, and the file contains two U+2019 characters, so the last
field is cut and `read.dcf` rejects it. Use `git clone` + `R CMD INSTALL` instead;
`/workspace/siRNA/bin/install_seedmatchr.sh` records the whole recipe, and
`/workspace/siRNA/bin/seedmatchr_smoke.R` is a verified smoke test.

### Genomics volume — assessed, not useful for labels

`/workspace` holds a **somatic variant-calling / biomarker pipeline** (exome, Mutect2
TLOD, VEP cache, OncoKB, SRA accessions). The only expression data is **cancer
immunotherapy RNA-seq** (`atharva_pips/from_pod2_ici_lung_20261029/counts_*`, plus
GSE78220 melanoma anti-PD-1 and IMvigor210 bladder on the earlier pod).

**There is no siRNA, RNAi, shRNA or knockdown data anywhere on it.** Searched directly.
It has **no perturbation arm**, so it cannot produce L2 labels — a label needs a
measured before/after of an siRNA being introduced.

**Verdict: keep it attached (it is free to leave, and it supplies conda + R 4.5.3), but
it contributes no labels.** Do not spend time mining it.

---

## 5. Decisions already made — do not relitigate

### 5.6 The external CRISPRi route does not rescue §5.5 either (researched 2026-12-03)

§5.5 ends by naming two things that could settle the downstream-of-target question. The
first -- an external CRISPRi signature independent of our batch structure -- was
researched. **It is not available at the coverage we would need.**

**The binding constraint is structural.** The HepG2 and Jurkat arms of Nadig et al. 2025
are **DepMap common-essential libraries**, not genome-scale. Our targets are liver genes
and mostly not essential, so they were never perturbed. The genome-scale arm (Replogle
2022) is **K562 only**.

| gene | HepG2 | fallback |
|---|---|---|
| **EIF1AX** | ✅ ready now | K562, RPE1 |
| **NCL** | ⚠ in the Nadig screen but dropped by the only processed table; ENCODE `ENCSR013PBS` has HepG2 bulk RNA-seq | K562 |
| INHBE, TRUB1, APOC1, EDEM2, SLC29A1, ZHX2 | ❌ never targeted | K562 GWPS only |
| **SULT1A4** | ❌ **unobtainable** | ❌ nowhere |

**SULT1A4 is unobtainable, not merely missing.** It is an inverted 16p11.2 duplication
with sequence identical to SULT1A3, so no CRISPRi guide addresses it distinctly and the
library designers kept only SULT1A3. It is also absent from every *readout* space. Do not
silently substitute SULT1A3.

**A second trap in the K562 fallback:** INHBE, EDEM2, ZHX2 and SULT1A4 are not *measured
genes* in the K562 GWPS readout space either. So K562 is wrong twice -- wrong cell type,
and a readout space missing the liver genes.

**The finding that matters most, and it is a prediction about the experiment we did not
run.** The agent pulled the one usable HepG2 signature live (EIF1AX, 6,642 rows,
self-knockdown log2FC -2.95 at p_adj 5.2e-33, 60 downstream genes at FDR<0.05) and the top
hits are `PSMA7`, `EEF1A1`, `RPL7`, `RPL6`, `SNHG5`, `TPT1`, `RPS27A` -- **proteasome and
ribosomal protein genes.** That is exactly the housekeeping/stress axis §5.4 flags as the
baseline that decides this. On that evidence the external signature would likely have been
**competitive with its own control**, i.e. the same null §5.5 reached by another route.

**Verdict: do not spend the 865 MB.** n=9 was already "a diagnostic, not a result"; n=2
in-context is not worth it. **The remaining way to settle this is client data where
project != target** -- which is now a concrete line item for the data-design ask.

Sources, for whoever revisits: Arc Institute PIE DE tables
(`huggingface.co/datasets/arcinstitute/PIE_replogle_nadig_essential`, per-cell-line
Parquet, **declares no licence** -- flag before use); Replogle 2022 processed pseudobulk
(figshare+ `10.25452/figshare.plus.20029387`, CC BY 4.0) and AD p-values
(`10.25452/figshare.plus.21632564`, CC0); GEO `GSE264667` is **raw counts only**; ENCODE
`ENCSR013PBS` (NCL in HepG2, unrestricted terms) is the cheapest route to NCL. scPerturb
and the Virtual Cell Challenge were both ruled out.

### 5.5 ⚠ Downstream-of-target does NOT explain the residual (tested 2026-12-03)

`scripts/downstream_evidence.py`, reports in `reports/downstream_evidence*.json`.

**The question.** `docs/recall_ceiling.md` leaves ~66% of measured down-calls unattributable
to hybridisation. Leading hypothesis: they are the secondary consequence of the *intended*
target falling. If true, filling `labels.exclude_pathway_genes` would shrink the residual.

**The design, and why it is within-dataset.** DeepRNAi already contains the experiment:
many guides share a target (EIF1AX 84, EDEM2 54, NCL 44 ...) and **guides against one
target have different seeds**, so they differ in off-target profile while sharing the
on-target consequence. Evidence is built **leave-one-guide-out** — for compound `c`, the
downstream set comes from the *other* guides against the same target — and scored through
`labels/attributable.py` as a population rate, never as a per-transcript relabelling. A
**count-matched different-target control** absorbs generic ribosomal/proteostasis/stress
signal, which is the "uninteresting positive" any such test invites.

**Result: a real association, ~6 percentage points, reproduced by two independent
constructions.**

| construction | same-target ceiling | matched control | net |
|---|---|---|---|
| vote, support 0.50 | 0.3% | 0.0% | ~0.3 pp |
| vote, support 0.30 | 0.6% | 0.1% | ~0.5 pp |
| **vote, support 0.15** | **9.1%** [7.3, 11.2] | 2.8% [2.0, 3.7] | **~6.3 pp** |
| **mean log2FC <= -0.10** | **8.7%** [6.4, 10.1] | 3.2% [1.4, 5.1] | **~5.5 pp** |

(The strict vote rule finds almost nothing because it demands a transcript independently
clear FC+FDR in half the other guides — a subtle shared shift never does. Loosening it, or
averaging effect size instead, is what exposes the signal.)

**⛔ But it is NOT demonstrably biological, and must not be used.** In DeepRNAi
`project_id` **is** the target gene, so "shared across same-target guides" is identical to
"shared across same-project guides" — project-level batch is an alternative explanation
the different-target control cannot rule out, because that control sits in other projects
by construction.

The discriminating test compares **within** a target, holding project and batch fixed: a
genuine downstream consequence should be stronger in a compound that actually knocked its
target down (on-target log2FC ranges -3.97 to +1.61, so there is real contrast). Prediction:
negative rho. Result over 139 compounds:

| target | n | Spearman rho |
|---|---|---|
| TRUB1 | 10 | **-0.418** |
| EDEM2 | 37 | **-0.322** |
| EIF1AX | 45 | -0.058 |
| NCL | 28 | +0.088 |
| SLC29A1 | 5 | +0.300 |

Two targets support it, the largest (EIF1AX, n=45) is null, one runs the wrong way. The
pooled -0.235 does **not** hold target fixed and is therefore not evidence. **Verdict: the
~6 pp excess is a statistical association that this dataset cannot separate from project
structure.** Do not fill `exclude_pathway_genes` from it and do not quote the 6 pp as
"downstream biology".

**What would settle it** — either is a real experiment, not a re-analysis:
1. ~~An external CRISPRi Perturb-seq signature.~~ **Researched and ruled out -- see
   §5.6.** No genome-scale HepG2 screen exists; coverage is 2 of 9 genes in the right
   cell line.
2. **Client data where project != target**, which breaks the confound by design. Worth
   stating in the data-design ask: *projects that each span more than one target gene are
   substantially more informative than projects that do not.*

### 5.4 CellGemma assessed 2026-12-03 — cleared on licence, not used, but it pointed at a real gap

Full entry in `third_party/LICENCES.md`. Short version:

**Apache 2.0, ungated, commercially usable** — verified at `huggingface.co/google/cellgemma-e4b`
(`gated: false`, unauthenticated HEAD on the safetensors returns 200). This is NOT the
AlphaGenome situation: that exclusion rested on two legs (non-commercial licence AND wrong
layer) and here the licence leg fails completely.

**Not used, on fit.** The perturbation enters as an **identity** — drug name + SMILES, a
gene-knockdown knowledge-graph sentence, or a cytokine — never a nucleotide sequence. So:

- It cannot score a guide for off-targets (nothing to put the sequence into).
- It cannot rank two siRNAs against the same target, because its prediction is constant
  within a (target gene × cell context) cell. That rules it out for on-target efficacy too.
- All genetic training is **CRISPRa/CRISPRi — no RNAi, shRNA or ASO dataset anywhere.**
- It explicitly does **not** predict cell viability, and cytotoxicity is part of our
  unattributable residual.

**⬅ THE FINDING WORTH ACTING ON — the inversion.** The quantity we want (population-average
downstream response to the intended target falling, so we can account for part of the
unexplained ~66%) is CellGemma's **required input**, not its output: it predicts the
*cell-specific residual from* that prior. That prior is available directly from public
genome-scale **CRISPRi Perturb-seq (Nadig & Replogle, which covers HepG2** — one of
DeepRNAi's two cell lines) with no 4.5B-parameter model involved.

And we already have the slot for it: **`labels.exclude_pathway_genes` in
`config/default.yaml:204` is still `[]`**, which `LabelConfig.describe()` reports on every
run as "the §5.1 exclusion is target-only". Nine gene sets (EIF1AX, INHBE, NCL, SULT1A4,
TRUB1, APOC1, EDEM2, SLC29A1, ZHX2), optionally × 2 cell lines, closes it.

**How to use it — do NOT subtract from the label.** Subtracting a model's prediction from
ground truth makes the label model-dependent and reintroduces exactly the circularity
`labels/attributable.py` was built to avoid. Instead add it as a **third evidence arm**
beside "canonical seed site" and "near-match" in `attributable_fraction()`: evidence =
"this transcript is in the known downstream set of this compound's intended target".
That touches rates only, never a per-transcript assignment, so every harness claim stays
as honest as it is today.

**The baseline that decides it.** The likeliest positive result is the uninteresting one:
any large perturbation signature is topped by ribosomal/proteostasis/stress genes, and our
unexplained down-calls are enriched in exactly those. **A housekeeping/stress gene list
must be scored the same way as a control.** If the CRISPRi signature does not beat it, we
have explained nothing. Note also this rests on **9 biological units** — n=9 is why this is
a diagnostic, not a result.

### 5.3 ⚠ RESEARCH FINDINGS 2026-12-03 -- two corrections

**(a) EternaFold is NOT a drop-in replacement for RNAplfold.** Its licence is clean --
the LICENSE file at `WaymentSteeleLab/EternaFold` (master) holds two BSD-style blocks
(CONTRAfold-SE/EternaFold, Stanford; and CONTRAfold, Chuong Do 2006), with **no**
non-commercial or field-of-use clause, so it does not inherit CONTRAfold's historical
academic restriction. **But its documented interface computes only GLOBAL partition
functions and GLOBAL base-pair probabilities.** There is no `-W`/`-L`/`-u` equivalent,
no windowed mode and no `_lunp`-style output.

That is a capability gap, not adapter work. Our 3' UTRs average ~1,900 nt and reach
74,707 nt, where global folding is both expensive and biologically wrong -- local
folding is the whole point. **So "swap EternaFold in before shipping" is not a small
change**, and the register's CONDITIONAL-on-ship status for ViennaRNA is more costly
than it looked. Options if accessibility turns out to matter: build local windowing over
EternaFold ourselves and validate it against RNAplfold; rebuild ViennaRNA with
`--disable-naview` and get commercial terms in writing; or check RNAstructure (GPL-2),
which was never assessed for a local mode.

**(b) ICH S13 is a DRAFT, not a final guideline.** The ICH page lists
"S13 -- Nonclinical Safety Studies for Oligonucleotide-based Therapeutics" with status
**"In Process"**. Endorsed by the ICH Assembly June 2023; a draft guideline PDF is
linked (filename suggests 2026-11-24). **Its text could not be read** -- the PDFs are
binary and `pip install pypdf` was denied by the permission classifier.

So **do not state ICH S13 requirements as settled** anywhere in a deliverable. Several
places in this repo currently imply they are (e.g. "under ICH S13 each identified
off-target invites experimental follow-up"). Those should be softened to "the draft ICH
S13 guideline, currently in process" until someone reads the draft. To check it, open
the PDF in a browser or run `pdftotext`, from
`https://ich.org/guidelines-under-development/s13/`.

**(c) AttSiOff licence still UNVERIFIED.** No repository was located in two search
passes. Paper: Springer `10.1007/s44258-024-00019-1`; preprint
`10.1101/2023.11.24.568517`.

### 5.1 ⚠ POLICY CHANGE (2026-12-03): research phase, research licences allowed

**Nothing is being delivered to the client yet. We are testing and doing research.**
The user has confirmed that components under a **non-commercial / research** licence
**may be used now**. That reopens options `third_party/LICENCES.md` excluded on
commercial grounds. The register is still correct — it records the *commercial*
clearance each component will need — but it is no longer the gate on what may be run
today.

The licences in play split into three kinds, and they behave differently:

| kind | examples | effect of this policy |
|---|---|---|
| **Use-restricted** (non-commercial use is the restriction) | ViennaRNA `naview.c`, CMsiRNAdb, AlphaGenome 2 | **Unlocked for research.** Using them now is within their terms. |
| **Distribution-triggered** (GPL) | siSPOTR + its POTS/SPS tables, bowtie2, RNAstructure | **Nothing changes.** These never restricted internal *use*; the obligation appears only on conveying. Already fine, still needs handling at ship time. |
| **Paid proprietary** | OligoFormer | **Still excluded.** There is no free research grant to invoke — commercial use is permitted only "subject to payment", with a competing-products bar. |

**The guardrail is now BUILT** (`src/sirna_ot/compliance.py`, 29 tests). Two gates,
because one is trivially bypassed:

1. **Declaration** — `compliance.research_only_enabled` lists what a run may use.
   `config/mode_client.yaml` pins `phase: deliverable`, so client mode refuses any
   research-only component at config load. Unknown names are rejected, not ignored, so
   a typo cannot silently disable the guard.
2. **Use** — every call site calls `compliance.require_component(config, name)`, which
   refuses unless the component is *both* declared *and* permitted by the phase.

Gate 1 alone is bypassed by not declaring; Gate 2 alone leaves no reviewable record of
what a run depended on. `results_disclaimer()` emits the line for a provenance record,
so results needing re-derivation before a deliverable are **known rather than guessed
at**. `third_party/LICENCES.md` carries the matching `RESEARCH-OK` state and, for each
component, the clean alternative to swap in.

**What this unlocks in practice right now:** ViennaRNA `RNAplfold`, and therefore the
§6.1 **Structure / target-accessibility** feature family, which was the main Phase 4
blocker. That is on the critical path rather than a nice-to-have — see §7.


All in `third_party/LICENCES.md` with reasoning. Summary of the binding ones:

| Component | Decision |
|---|---|
| **ViennaRNA** | `naview.c` is **non-commercial only** and bioconda ships it inside `libRNA.a` — confirmed in the wild. Must build `--disable-naview`, or prefer **EternaFold (BSD-3)**. |
| **AlphaGenome 2** | **EXCLUDED.** Non-commercial API; commercial is private-preview only. *Also the wrong layer* — it models DNA-variant effects on transcription, not RNA knockdown. Preprint is CC-BY-NC. |
| **OligoFormer** | **EXCLUDED.** Paid proprietary, bars "competing products". |
| **CMsiRNAdb** | CC-BY-NC-ND — benchmark only, never in a deliverable. |
| **DeepRNAi dataset** | **CC BY 4.0 — usable.** 1,844,382 rows, 240 siRNAs (verified by count). The *manuscript* is CC-BY-NC-ND; cite it, don't lift from it. |
| **SeedMatchR** | MIT — cleared. Needs R. Phase 3. |
| **siDirect** | No licence stated → **clean-room reimplementation only**. Done. |
| **bowtie2** | GPL-3. Fine as an arm's-length subprocess; **shipping the container is conveyance** and needs sign-off. |
| **siSPOTR POTS/SPS tables** | GPL repo artefacts — **validate against, never commit**. Tests locate by path and skip if absent. |

### Open items needing human/legal sign-off
1. bowtie2 GPL-3 conveyance if a container ships.
2. Accessibility engine choice (recommend EternaFold).
3. siDirect **patent** FTO — copyright is fine, patents were never searched.

---

## 6. Known gaps

- **The baselines have still not been scored on measured knockdown.** Labels now exist
  (Phase 3) and DeepRNAi is ingested, but our enumeration cannot yet reach its RefSeq
  readout transcripts — see §7. This is the single most valuable open item.
- **The DeepRNAi label numbers use the dataset's own seed annotation**
  (`best_match_type`), not ours. Honest and labelled as third-party in the report, but
  it means we have not yet cross-checked our seed route against real data.
- **Dose is absent from DeepRNAi entirely**, so no dose-conditioned claim can be made
  from it. The config refuses to assert one. §5 calls off-target burden steeply
  dose-dependent, so say this in any deliverable built on DeepRNAi alone.
- **`exclude_pathway_genes` is empty.** §5.1 excludes the intended target "and its
  immediate pathway"; only the target half is applied. Needs a pathway gene set.
- **siDirect 21.5 °C threshold not re-derived.** It came from Freier 1986 parameters;
  we compute Tm with Xia 1998, a different scale. Ranking is unaffected; the binary
  verdict carries the caveat into every report until refitted.
- **POTS percentile conversion missing.** Needs the seed route over all 16,384 7-mers
  (~41 CPU-hours). Ranking works on the raw score meanwhile.
- **3′ UTR extraction is GENCODE-only.** Ensembl (rat, cynomolgus) raises
  `NotImplementedError` — needs GTF parsing. Near-match works for all four species.
- **No TargetScanTools cross-check** of site typing (§3.2).
- **Uncommitted, unrelated:** `C:\IndiskaAI\siRNA\sispotr-project` has pom.xml edits
  (Java 1.7→1.8, JUnit 4.8.2→4.13.2) that make it build. Never decided whether to keep.

---

## 7. THE NEXT STEP

**Phase 4 (§6.1), starting with the Structure / target-accessibility family**, because
that is the one family with a live mechanistic hypothesis behind it rather than a box to
tick.

### Why this one first

`docs/recall_ceiling.md` establishes that only **32.9% [26.1%, 40.0%]** of measured
down-calls are attributable to a canonical seed site, and that running the full
near-match route raises it to just **34.1%**. So ~66% of the signal is unexplained by any
hybridisation evidence we currently compute. **Accessibility is the most plausible
mechanistic explanation for part of that gap**: a seed site in a structurally occluded
3' UTR region should not repress, so accessibility could both (a) remove false positives
from the 27% of pairs that carry a site, and (b) in principle reveal nothing at all for
the 73% that do not — which would itself be informative, since it would say the gap is
assay/biology rather than mechanism.

§5.1 unlocked ViennaRNA `RNAplfold` for research use, which is what makes this testable.

### Concrete steps

1. ~~Build the `research_only` guardrail first~~ — **DONE** (`compliance.py`). Wire
   ViennaRNA by declaring `compliance.research_only_enabled: [viennarna]` and calling
   `require_component(config, "viennarna")` inside the structure adapter before it
   shells out.
2. **Wire `features/structure.py`** behind the existing `FeatureFamily` protocol, with
   ViennaRNA `RNAplfold` as a digest-pinned container, mirroring the bowtie2 runner in
   `enumerate/align.py` (that pattern works and Docker 29.6.2 is available locally).
   Several window sizes, as §6.1 asks. **Build with `--disable-naview` if building from
   source**; the bioconda `libRNA.a` is known to contain naview symbols.
3. **Test the hypothesis directly before building more features:** among the 27% of
   pairs that carry a seed site, does accessibility separate the ones that fell from the
   ones that did not? Use `labels/attributable.py` to see whether "seed site **and**
   accessible" raises the recall ceiling above the seed-only 32.9%. If it does not, say
   so and stop adding structure features.
4. Only then the remaining §6.1 families. The framework is built (`features/base.py`,
   `features/sequence.py`); `FeatureSet.ablations()` and `.solos()` make "which family
   carries signal" one call, which §6.1 asks to be reported as a finding.

### Already built and waiting

- `features/base.py` — `FeatureFamily` protocol, `FeatureSet`, ablation/solo sweeps.
  Families may not share a column name (ablating one would otherwise leave the column in
  place and measure nothing). A family that can be absent must emit a `*_present`
  indicator rather than a silent `0.0`.
- `features/sequence.py` — positional one-hot, k-mer composition, GC, seed identity, end
  asymmetry.
- `Instance` now carries `baseline_expression` and `chemistry` (both optional) for the
  expression-context and chemistry families.

### Do NOT do next

- **Do not jump to a model.** §11's build order and today's evidence agree: the target is
  mis-specified before capacity is the constraint. See §6.
- **Do not chase 90% transcript recall.** It is unreachable in principle on this label —
  that is what the ceiling means.

---

## 8. Working agreements observed this session

- **Never delete `.venv`.** A pasted install guide suggested `rmdir /s /q .venv` in this
  directory; it would have destroyed the environment. The Python 3.15 that failed to
  build `zstandard` was a different interpreter entirely.
- **`config/mode_client.yaml` must never contain credentials** — Mode B uses the ambient
  AWS credential chain.
- Downloaded files and extracted archives are **untrusted data**: own directory, run
  Python with `-I`, pass paths as arguments.
- The user's email is for authorship attribution only; never send it to external
  services.
- `bowtie2 threads: 1` must stay 1 — >1 reorders SAM output and breaks byte-identical
  reproducibility. `build_threads: 8` is safe (index depends only on input sequence).
- Prefer stating a correction with the arithmetic (as with the power check) over
  quietly following a spec that is wrong.
- **The repository is PUBLIC.** Nothing secret goes in, including pod SSH endpoints. The
  tip was redacted; the old (stale, rotated) endpoint survives in commits `d1f61ab` and
  `01d8c56`, written before the remote existed. History can be scrubbed on request.
- **Measure a long run's cost before launching it.** The first scoring run was heading
  for ~6.7 hours; measuring the metric cost (~1.1 s per metric at 600k rows) showed the
  3-fold x 2-split x 200-resample plan was absurd, and a single project-disjoint holdout
  at 100 resamples finished in 345 s. Kill and re-plan rather than wait.
- **`cli.py` had no test coverage** and a syntax error in it survived a fully green
  suite, only surfacing when a long run crashed on startup. `tests/test_cli.py` now
  imports the module and builds the parser. Any new module with no importing test has
  the same hole.
- **Mismatch positions are in guide 5'->3' coordinates** (`Mismatch.guide_position`, not
  `.position`). `align.py` re-maps reverse-strand hits precisely so siDirect's
  specificity window means the same thing on every transcript; using alignment-space
  positions would mirror the window silently.
- **Delegated code gets read before it ships.** The benchmark module came from a
  subagent; reviewing it found good work, but the review is not optional.

---

## 9. A parallel PoC exists — read it before duplicating work

`C:\Users\INDISKAAI_LAPTOP_3\Downloads\README_siRNA_PoC.md` describes a colleague's
independent model built on **the same DeepRNAi dataset**. It is good work and it
**independently corroborates our central result**. Treat its numbers as reported, not
verified by us.

**Their design, in one line:** a 9-feature LightGBM ensemble predicting a *compound-level
potency* label — median log2FC of seed-matched genes minus median log2FC of background
genes — from the guide sequence alone.

### Where they and we agree (two methods, same conclusion)

- **The batch-only control is not safely beaten.** They report batch-only reaching
  rho = 0.25 on the official split against their model's 0.332 [0.109, 0.531] — the CI
  straddles the control, and they call that split "partly confounded". Our harness found
  batch-only AUROC **0.661** vs POTS **0.631**, CIs overlapping. Different metric,
  different unit, same verdict.
- **Split choice dominates.** They measure random-split 0.80 → strict 0.23–0.36, a 3.5x
  overstatement. That is what our §6.3 inflation table exists to expose.
- **Raw DE counts are the wrong target.** They rejected "total damage" because it mostly
  counts seed-site frequency, which public tables already predict. Our Phase-3
  sensitivity report reached the same place from the other direction (DE-count vs
  seed-enrichment: rho = -0.145, 0/20 shortlist overlap).

### Where their design is ahead of our default

Their potency label is compound-level and **mechanism-specific by construction**, so it
is largely immune to the recall ceiling — it never asks the model to explain the ~66% of
down-calls that are not hybridisation-driven. Our headline scoring used
`transcript_level`, which §5.4 itself flags as "highest risk of self-deception". **Their
target shape is the better one for compound ranking**, and it is close to our
`seed_enrichment` strategy (difference of medians rather than an odds ratio).

### Two swap-before-ship items (NOT blockers now — see §5.1)

Both are distribution-triggered, so they are fine for research and must be swapped
before anything is conveyed:

1. `pots_log_rc`, their top feature (35% of model decisions), is a lookup into the
   **siSPOTR POTS table** — a GPL repo artefact our register marks "validate against,
   never ship".
2. Their siDirect seed-Tm is **ported from the Perl and verified against it**. Our
   register requires **clean-room reimplementation only**, since siDirect states no
   licence anywhere.

**Both already have clean replacements in this repo** from Phase 2: our POTS
reimplementation matches published inter-guide ratios to +1.8%/-2.8%, and our
thermodynamics reproduces the SPS table exactly (16,384/16,384, max error 0.000000
kcal/mol), validated by path without ever committing the table.

### The merge worth proposing

Run their model through **our §6.3 harness** — it would inherit project-disjoint splits,
cluster-bootstrap CIs, the mandatory batch-only control and the power check — with our
clean-room POTS and siDirect replacing the two encumbered features. One change that
de-risks the deliverable and strengthens the validation at the same time.

Their chemistry demo is also our Egli/Manoharan case measured: one sequence in three
chemistries, GNA7 shifting measured potency from -0.156 to -0.070 while a sequence-only
model scores all three identically. They call it a gap they cannot fill; our
`CompoundRecord` already keys identity on (sequence, chemistry, format) and refuses to
load same-sequence/different-outcome records with no chemistry.
