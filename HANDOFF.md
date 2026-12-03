# HANDOFF — read this first

Continuity file for picking up this project in a new session. Updated **2026-12-03**.

> **If you are a fresh session:** read this file, then `README.md`, then
> `docs/phase1_results.md`, `docs/phase2_baselines.md`, `docs/validation_harness.md`.
> Do not re-derive decisions already recorded in `third_party/LICENCES.md`.

## ⏳ IN FLIGHT

**Nothing.** The pod conda env finished and SeedMatchR 2.0.0 is installed into it.
The working tree is clean and the suite is green.

> **The pod should be STOPPED.** Phase 3 runs entirely on the laptop. `/workspace` is a
> persistent network volume, so `/workspace/siRNA/env` (python 3.11.18, R 4.5.3,
> bowtie2 2.5.5, SeedMatchR 2.0.0) survives a stop. Endpoints rotate on restart.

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
| RefSeq cache (dataset-scoped) | `data/cache/refdata/human_refseq/refseq-110/` (~574 MiB, md5-verified) |
| DeepRNAi dataset | `data/raw/deeprnai/` (68 MiB, CC BY 4.0) |
| bowtie2 index | `data/work/human/transcripts.*.bt2l` (2,167 MiB, ~25 min to rebuild) |

```bash
cd C:/IndiskaAI/siRNA/sirna-offtarget
.venv/Scripts/python -m pytest -q -m "not docker"    # 268 tests
.venv/Scripts/python -m pytest -q                    # adds docker-dependent tests
```

**Correction to a figure this file carried before:** it claimed 241 passing tests. The
real count at commit 01d8c56 was **230** (verified by running it in the main checkout);
241 was never right. Phase 3 adds 38, giving **268**.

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
| **4 — Features** | **§6.1** | ⬅ **NEXT.** |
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

**Phase 3.5 — RefSeq reference data (§3.1), so the baselines can be scored on measured
knockdown.** This was the *point* of ingesting DeepRNAi and it is the one thing Phase 3
could not finish.

### Why, with the arithmetic

DeepRNAi's readouts are **NCBI RefSeq v110** accessions; our reference is GENCODE v50.
Mapping between them was investigated and **rejected on the numbers**:

| route | readouts resolved | of 9,189 |
|---|---|---|
| `gencode.v50.metadata.RefSeq`, version-stripped | 8,474 | 92.2% |
| …of those, with a **byte-identical 3' UTR** | **7,487** | **81.5%** |
| RefSeq release 110 directly | **9,189** | **100%** (9,181 with a non-empty 3' UTR) |

Mapping substitutes a different 3' UTR for roughly one readout in five while the label
stays attached — 215 mapped pairs share under half their 7-mer seed sites. The 703 `XM_`
accessions are structurally unmappable: GENCODE never cross-references Gnomon models.
Gene-symbol mapping is not a mapping — 9,087 symbols resolve to 260,810 candidate
transcripts, mean 28.7 each.

### What to do

1. Add `source: "refseq"` to `SpeciesRef` and a third producer in `refdata/extract.py`.
   Pinned base URL, md5-verified, nothing resolving to "latest":
   `https://ftp.ncbi.nlm.nih.gov/genomes/all/annotation_releases/9606/110/GCF_000001405.40_GRCh38.p14/`
   - `GCF_000001405.40_GRCh38.p14_rna.fna.gz` (133 MB) — sequences.
   - `GCF_000001405.40_GRCh38.p14_rna.gbff.gz` (468 MB) — **prefer this** for UTR spans:
     its `CDS 71..4495` is already in *transcript* coordinates, a substring operation.
     The 57 MB `_genomic.gff.gz` also works but disagrees with the FASTA length for 118
     transcripts (indels/poly-A relative to GRCh38), and 19 readouts sit off the primary
     `NC_` chromosomes.
   - Terms: NCBI places no restrictions on use or redistribution. Record it in
     `third_party/LICENCES.md` under reference data.
   - Keep GENCODE v50 as the production reference; RefSeq 110 is **dataset-scoped**, used
     for scoring against DeepRNAi.
2. Run the seed route + near-match over the 9,189 readout transcripts for the 227 guides.
3. Score siDirect, POTS and the batch-only control against the Phase-3 labels through the
   §6.3 harness. **Use `strategy: seed_enrichment`** — §1 above says why DE-count would
   measure the wrong thing. Report both, since the harness is built for exactly this.
4. Then swap `SuppliedSeedAnnotator` for `InternalSeedAnnotator` and `SeedMatchRAnnotator`
   and compare the three. The DeepRNAi numbers in `docs/phase3_labels.md` currently rest
   on the dataset's **own** seed annotation, which the report labels as third-party.

### Splits, when you get there

DeepRNAi's published train/test split **is target-disjoint** (train: EIF1AX, INHBE, NCL,
SULT1A4, TRUB1; test: APOC1, EDEM2, SLC29A1, ZHX2), so it already meets the §6.3 headline
discipline, and its **76 held-out compounds clear the 41** the power check demands. But
`project_id` is a declared proxy for a programme and there are only **9** of them behind
240 compounds, so project-disjoint *k*-folds are coarse. Prefer the published split.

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
