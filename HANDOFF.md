# HANDOFF — read this first

Continuity file for picking up this project in a new session. Updated **2026-12-03**.

> **If you are a fresh session:** read this file, then `README.md`, then
> `docs/phase1_results.md`, `docs/phase2_baselines.md`, `docs/validation_harness.md`.
> Do not re-derive decisions already recorded in `third_party/LICENCES.md`.

## ⏳ IN FLIGHT at the moment this was written

A **conda env build is running on the pod** and was not finished when the session ended:

```bash
ssh root@213.173.105.96 -p 28462 -i ~/.ssh/id_ed25519
tail -5 /workspace/siRNA/logs/bootstrap.log
ls /workspace/siRNA/env/bin/{python,R,bowtie2}       # exist => it finished
```

The command that was launched (re-run it if the env is missing or broken):

```bash
/workspace/miniforge3/bin/conda create -y -p /workspace/siRNA/env \
  -c conda-forge -c bioconda python=3.11 'r-base=4.5' bowtie2 samtools pip
```

**Do not add ViennaRNA to that list** — see §5. Nothing downstream of this had started,
so no partial work is at risk; the repo is clean and all 241 tests pass.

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
| L2 | Which transcripts measurably fall? | **This is what we predict. Not built — no labels.** |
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
| **This repo** | `C:\IndiskaAI\siRNA\sirna-offtarget` (git, branch `master`) |
| Legacy Java siSPOTR repo | `C:\IndiskaAI\siRNA\sispotr-project` — **reference only**, GPL |
| Local venv | `.venv` — **Python 3.11.15**. Do not delete. |
| Reference data cache | `data/cache/refdata/human/gencode-50/` (~900 MiB, re-downloadable) |
| bowtie2 index | `data/work/human/transcripts.*.bt2l` (2,167 MiB, ~25 min to rebuild) |

```bash
cd C:/IndiskaAI/siRNA/sirna-offtarget
.venv/Scripts/python -m pytest -q -m "not docker"    # 241 tests, all passing
.venv/Scripts/python -m pytest -q                    # adds docker-dependent tests
```

**Git identity is set locally in this repo** (`git config --local`), because it is not
set globally and commits fail without it.

---

## 3. Phase status

| Phase | Spec | Status |
|---|---|---|
| 1 — Enumeration | §3 | ✅ **Done.** Validated on full human transcriptome. |
| 2 — Baselines | §4 | ✅ **Done.** POTS matches published values within 2.8%. |
| Validation harness | §6.3 | ✅ **Done.** Built before the first model, as required. |
| **3 — Labels** | **§5** | ⬅ **NEXT. The bottleneck.** |
| 4 — Features | §6.1 | Blocked on labels. |
| 5 — Models | §6.2 | Blocked on labels. |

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

---

## 4. The compute pod

> ⚠️ **Pod endpoints rotate every time the pod is restarted.** The user has already
> replaced the pod three times this session. Always ask for the current SSH line rather
> than reusing one from this file. The SSH key is `~/.ssh/id_ed25519` (not stored here).

**Current pod (2026-12-03):** `ssh root@213.173.105.96 -p 28462 -i ~/.ssh/id_ed25519`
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

**Why the pod matters:** Phase 3 needs **R** for SeedMatchR, which is not installed on
the Windows laptop. Phase 4 needs an accessibility engine at scale.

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

- **No labels.** Everything is validated against published *predictions* or synthetic
  data. Nothing has touched measured knockdown.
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

**Phase 3 — label construction (§5).** Four strategies behind one interface:

1. **DE-count** — transcripts down beyond FC + FDR, excluding intended target/pathway.
2. **Seed-enrichment (preferred)** — are seed-complement-bearing transcripts enriched
   among the downregulated? Integrate **SeedMatchR**, do not reimplement.
3. **Binary clean/promiscuous** — thresholded, for presentation.
4. **Transcript-level** — highest resolution, **highest risk of self-deception**.

Plus, as **first-class config, not preprocessing**: expression filtering, detection-power
correction, and dose/cell-system as **covariates — never averaged away**. Combining true
replicates within one condition is a *separate* operation; keep the two distinct in code.

**Acceptance:** switching label strategy is a one-line config change, and a sensitivity
report shows how conclusions move across all four.

### Concrete immediate actions

1. **Bootstrap the pod env** — in progress at the time of writing. Create
   `/workspace/siRNA/env` via the existing `/workspace/miniforge3/bin/conda`, with
   `python=3.11 r-base bowtie2 samtools`. **Do not install ViennaRNA** (see §5).
2. **Install SeedMatchR** (MIT, GitHub `tacazares/SeedMatchR`) into that env.
3. **Ingest DeepRNAi** (CC BY 4.0) — the only licence-clean real labelled dataset
   identified. 240 siRNAs comfortably exceeds the 41 the power check demands. **This is
   the first chance to score the baselines on measured knockdown.**
4. Build `src/sirna_ot/labels/` with the four strategies behind one interface.

### ⚠ Chemistry is a data-integrity issue, not just a feature
A single GNA nucleotide at **position 7 of the antisense strand** mitigated off-target
effects with potency maintained (Egli, Schlegel & Manoharan, *RNA* 29(4):402–414, 2023).
**Two rows with an identical 21-mer can legitimately carry opposite labels.** Make
chemistry a first-class key on the compound record from the start, and make the loader
**fail loudly** when two records share a sequence, differ in outcome, and record no
chemistry.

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
