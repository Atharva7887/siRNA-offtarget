# Third-party component licence register

Every component that could touch a commercial path is recorded here with its licence and
a clearance decision. `third_party/` itself is git-ignored; this file is tracked.

**Clearance states:** `CLEARED` (commercial use OK) · `CONDITIONAL` (OK only under a
stated condition) · `RESEARCH-OK` (usable in the current research phase; **must be
swapped before anything ships**) · `BENCHMARK-ONLY` (may not ship) · `EXCLUDED` (do not
use) · `UNVERIFIED` (must be resolved before shipping) · `NOT-USED`.

> Researched 2026-12-02 by reading LICENSE files directly rather than summary pages.
> **None of this is legal advice.** Items marked for sign-off need a lawyer.

---

## Current phase: RESEARCH / INTERNAL TESTING

**Decided 2026-12-03.** Nothing is being supplied to a client. The work is internal
research and testing, so **components with a research-only or non-commercial licence may
be used now.**

This is sound because **almost every obligation in this register is triggered by
*distribution*, not by use.** GPL-3 conveyance, the ViennaRNA "contact us for a
commercial product" clause, Bruccoleri's `naview` restriction on copies "made for
commercial purposes" — none of them fire when we run a tool on our own machine and keep
the output internal.

### The two risks that remain, and how they are controlled

Using a research-licensed tool is fine. Two things are still worth not doing by accident:

1. **Building a dependency that cannot be removed.** If an encumbered component is
   wired directly into the pipeline, removing it later is a rewrite rather than a
   config change. **Control:** every such component sits behind an interface with a
   clean alternative named in the register. §6.1 already requires feature families to
   be "independent, ablatable modules" — the same discipline covers this.
2. **Producing numbers that cannot later be reported.** A result computed with a
   non-commercial tool may not be usable in a client deliverable even though computing
   it was legitimate. **Control:** anything a `RESEARCH-OK` component contributes to is
   tagged in its provenance record, so the set of results needing re-derivation is known
   rather than guessed at.

### What this unlocks

| Component | Now usable? | Note |
|---|---|---|
| **ViennaRNA `RNAplfold`** | **Yes — the main unlock** | Unblocks the §6.1 Structure family (local target accessibility). `naview` is irrelevant to internal use. **Swap to EternaFold (BSD-3) before shipping**, which is why the interface matters. |
| NUPACK | Yes, but low value | Non-commercial academic. Marginal over ViennaRNA, needs an active subscription, and bans GUIs/web apps *even in research*. |
| CMsiRNAdb | Partly | `NC` no longer blocks us; **`ND` still does** — no derivative datasets, even internally. Fine as a chemistry-vocabulary reference. |
| DeepRNAi *manuscript* | Unchanged | Still cite, never lift text/tables/figures. The *dataset* was always CC BY 4.0. |

### What this does **not** change

- **AlphaGenome 2 stays EXCLUDED.** Its licence was the *second* reason. The first was
  that it is the wrong layer of biology — it models DNA-variant effects on transcription,
  not RNA-level knockdown — and that reason is untouched by a licence decision. Do not
  spend time on it.
- **OligoFormer stays EXCLUDED.** It is not research-licensed; it is **paid
  proprietary**, and its restriction bars using it "to develop competing products",
  which an off-target prediction service plausibly is. That clause is about intent, not
  about distribution, so the research phase does not neutralise it.
- **siDirect stays REIMPLEMENT ONLY.** Nothing here licenses copying unlicensed source.
- **The siSPOTR POTS/SPS tables stay "validate against, never ship."** Already honoured:
  tests locate them by path and the files are not committed.

## Register

| Component | Purpose | Licence | State | Notes |
|---|---|---|---|---|
| `bowtie2` | Near-perfect-match search (§3.3) | **GPL-3.0** | **CONDITIONAL** | Invoked as an unmodified binary in a container, never linked. Running it that way does not make our code a derivative work. **But shipping the container to a client is *conveying* it** under GPL-3 §4/§6, which obliges us to pass on the licence text and corresponding source for that exact version. Needs sign-off before any container ships. Bundled `third_party/libsais`, `simde`, `sse2rvv`, `cpuid.h` are **NOT VERIFIED**. |
| **EternaFold** | Target accessibility — **recommended** | **BSD-3-Clause** | **CLEARED** | The only unambiguously clean option found. No commercial carve-out, no contact-the-author step. Caveat: does not expose RNAplfold-style local accessibility out of the box, so it needs the most adapter work behind our interface. Parameter files are not separately licensed — inferred covered by the repo LICENCE. |
| ViennaRNA (`RNAplfold`) | Target accessibility (§6.1) | Bespoke notice, **no SPDX ID**; Debian classifies `non-free` | **RESEARCH-OK** → CONDITIONAL on ship | Commercial use *is* expressly granted, but two clauses bite: no redistribution "for any fee other than media costs", and "if you want to include this software in a commercial product, please contact the authors". Hosted use is probably within the grant; **shipping it to the client is the part that needs written clearance.** No commercial licensing desk, price or email exists publicly. |
| ↳ ViennaRNA `naview.c` | (bundled) | **Non-commercial only** (Bruccoleri 1988) | **RESEARCH-OK** → BLOCKER on ship | *"Copying… permitted provided that the copies are not made for commercial purposes."* **It is linked into `libRNA` by default.** A stock-built RNAplfold therefore contains non-commercial code. **Mitigation: build with `./configure --disable-naview`.** If we use ViennaRNA at all, this flag is mandatory and must be verified in the built binary. **Confirmed in the wild, 2026-12-03:** the bioconda package `viennarna-2.4.7-py27_2` on the team's RunPod pod ships `libRNA.a` **containing naview symbols**. The `RNAplfold` binary itself showed none (static linking pulls only used symbols), so that binary looks clean — but anything linking that `libRNA.a` would pull non-commercial code in. Do not reuse that environment for a commercial path without rebuilding. |
| RNAstructure | Accessibility fallback | **GPL-2.0** | CONDITIONAL | Second-cleanest. Fine as a separate process; a problem if linked or if we distribute modified source. |
| LinearFold / LinearPartition | Accessibility fallback | Bespoke — **verbatim clone of the ViennaRNA notice** | **NOT A FALLBACK** | Carries *exactly* the ViennaRNA ambiguity we would be trying to escape. LinearPartition does compute base-pair probabilities, which is tempting — but it is not licence-clean. |
| NUPACK | Accessibility fallback | Non-commercial academic only | **RESEARCH-OK** (low value) | Three independent blockers: non-commercial only; an explicit ban on web applications/GUIs; and termination unless a paid subscription is active. |
| `tacazares/SeedMatchR` | Seed-enrichment label (§5.2) | MIT | **CLEARED — IN USE** | **Integrated 2026-12-03.** v2.0.0, commit `2fc0c4f`, installed into `/workspace/siRNA/env` on the pod and driven as an arm's-length R subprocess by `labels/seedmatchr.R` — never linked, no code copied. Licence re-verified on the installed package: `License: MIT + file LICENSE`. Note the installed `LICENSE` is only the R-convention stub (`YEAR: 2025 / COPYRIGHT HOLDER: Eli Lilly and Company`); **`R CMD INSTALL` drops `LICENSE.md`, which holds the verbatim MIT text**. Copy `LICENSE.md` from the clone alongside it if the full text is needed for compliance. Its Bioconductor dependency tree is installed via conda and carries its own (Artistic-2.0 / GPL) terms — arm's-length subprocess use only, same rationale as bowtie2. **AnnotationHub is NOT used**: the seed functions take a plain `DNAStringSet`, verified empirically, so there is no hidden runtime download of third-party annotation. |
| `vagarwal87/TargetScanTools` | Cross-check site typing (§3.2) | MIT | CLEARED | Not yet cloned. Precomputed TargetScan **database tables** may carry separate terms — verify before using any shipped table. |
| `mrichter0/siRNA-Features` | Chemistry features (§6.1) | **MIT** | CLEARED | Circulating claim verified on all three points: MIT ✓, AutoGluon notebooks ✓, updated 2026-05-06 ✓. Paper: IJMS 26(14):6795, CC BY 4.0. Repo mixes code with third-party-derived data (raw counts, PDB 4f3t structures, force-field inputs) under one LICENCE; the MIT grant covers only what the author wrote. |
| **DeepRNAi benchmark** | Held-out validation anchor | **CC BY 4.0** | **CLEARED — IN USE** | **Both our build prompt and the circulating summary were wrong.** Dataset verified by direct count: **1,844,382 rows, 240 distinct siRNAs**. Repo LICENSE.md is CC BY 4.0 — commercial use and derivatives permitted with attribution. **Ingested 2026-12-03** from `github.com/deepgenomics/DeepRNAi`, `data/deeprnai_dataset.csv.gz`, sha256 `2bde8c699052884f1f7b5a1ebb70b46655964fa5931b9266153a63169f2e2f1a`. Row and siRNA counts re-verified by direct count. **CC BY requires attribution wherever this data or anything derived from it appears**; the required citation is carried in `labels/deeprnai.py::CITATION` and is emitted into every sensitivity report. |
| ↳ DeepRNAi *manuscript* | — | CC-BY-NC-ND 4.0 | BENCHMARK-ONLY | This is the source of the NC-ND confusion: it attaches to the **paper**, not the data. Do not lift its text, tables or figures into a client deliverable — cite it. |
| ↳ DeepRNAi *model/weights* | — | Proprietary, not released | NOT-USED | Only prediction columns from reduced models ship in the CSV. |
| siDirect 2.0 rule (§4.1) | Seed-Tm baseline | **No licence stated anywhere** | **REIMPLEMENT ONLY** | No Perl source is publicly distributed. The paper's availability section has no `License:` field, only *"Any restrictions to use by non-academics: Contact license@RNAi.jp"*. A paid commercial product (siDirectPlus) exists, so the authors do assert rights over something. The **paper** is CC BY 2.0, and algorithms/thresholds are not copyrightable — clean-room reimplementation from the paper is the standard low-risk route, which is what §4.1 already requires. |
| **CellGemma** (Google DeepMind) | Assessed: perturbation-response prediction (§6.1 expression context / L3) | **Apache 2.0** — verified at the model repo, ungated | **CLEARED on licence — NOT USED (wrong layer)** | **The licence is the most permissive of any external model assessed**, and this is explicitly *not* the AlphaGenome case: `license: apache-2.0` in the model-card frontmatter, the technical report's Code availability section releases weights, tokenizer **and** decoders under Apache 2.0, and the HF API reports `gated: false` (an unauthenticated HEAD on the safetensors returns 200). Commercial use permitted; §4 attribution obligations apply on redistribution and §6 grants no trademark rights, so a deliverable may not be branded "Gemma"/"CellGemma". Two caveats to record rather than paper over: the Gemma **Prohibited Use Policy** is hosted separately and the card does not incorporate it by reference — treat as a policy expectation and put it to counsel; and the card's "strictly for research purposes, not for clinical diagnosis" is an intended-use statement, not a licence term. **Not used because of fit, not licence.** Its perturbation input is an *identity* — drug name + SMILES, a gene-knockdown knowledge-graph sentence, or a cytokine — never a nucleotide sequence, so it cannot score a guide. It models the consequence of a knockdown **succeeding**, so it cannot discriminate between two siRNAs against one target (its prediction is constant within a target × cell cell), which rules it out for on-target efficacy too. All genetic training is **CRISPRa/CRISPRi; no RNAi, shRNA or ASO dataset**. It also explicitly does not predict cell viability, and cytotoxicity is part of our unattributable residual. **The useful part is its INPUT, not its output** — see the review-log row. |
| **AlphaGenome 2** (DeepMind) | Proposed: expression context (§6.1) | **Non-commercial research** via API; commercial only in **private preview** via Google Cloud | **EXCLUDED — wrong layer anyway** | Two independent blockers. **(1) Licence:** the API is "available today for non-commercial research"; commercial research is private-preview only, with an express-interest form and no published terms. Also "intended for research use only." Our client is a CDMO — commercial. **(2) Fit:** it is a DNA-sequence → regulatory-activity model (1 Mb input, conditioned on cell type; outputs expression, chromatin accessibility, histone marks, methylation). It models how DNA *variants* change transcription. It says nothing about RNA hybridisation, 3′ UTR seed silencing, transcript degradation or knockdown — the blog post and abstract do not mention siRNA, miRNA seeds, 3′ UTRs or RNA stability at all. The one adjacent use is **expression context** (which transcripts are present in the assayed system), and we get that far better from the client's own control RNA-seq in Mode B. bioRxiv 2026.11.11.765857 is **CC-BY-NC** — do not lift text or figures into a deliverable. |
| **AttSiOff** (Liu et al. 2024) | Candidate: efficacy model + seed filter | **UNVERIFIED** | **UNVERIFIED — assess before use** | Self-attention over **RNA-FM** embeddings. Its primary task is siRNA **inhibition (on-target potency)**; the off-target part is a *filtration module* that counts seed matches and ranks 3′ UTR sequences. So it is **not a Level-2 model** — it does not predict which transcripts measurably fall, and its off-target component is a less detailed version of our Phase-1 enumeration (no wobbles, bulges, mismatch position or near-match route). Validated on five Alnylam drugs plus AGT. **Licence not determined** — the repository and licence file were not reached; must be read directly before any use. Its real interest is as evidence that **RNA-FM embeddings** (§6.1 optional family) are worth trying. |
| **pssRNAit** (2020) | — | — | NOT-USED | Plant-focused siRNA design (the pss- lineage is plant small-RNA tooling). Out of scope for human/NHP therapeutics, same reason as si-Fi. |
| si-Fi / siRNA-Finder (2019) | — | — | NOT-USED | Long dsRNA in plants. Worth noting only that its method — sequence mapping **plus** RNAfold — is the same pairing we arrived at independently (bowtie2 + RNAplfold), which is mild corroboration of the Phase-4 design. |
| `lulab/OligoFormer` | — | **Paid proprietary** (© Tsinghua Univ.) | **EXCLUDED** | Reported as "non-commercial"; the reality differs. Commercial use is permitted **only "subject to payment"**, price unpublished, and restrictions prohibit using it "to develop competing products" — which an off-target prediction service plausibly is. PRC law, Beijing venue. Recommend excluding entirely rather than negotiating. |
| CMsiRNAdb | Chemistry reference | CC-BY-NC-ND 4.0 | **RESEARCH-OK (NC)** / **ND still binds** | BMC Bioinformatics, Jan 2026. 43,153 sequences from **90 patents**, 36 modification types. **NC-ND blocks commercial use and derivatives.** Also note it measures *on-target silencing efficiency*, not off-target effects, so its relevance is the chemistry vocabulary, not the label. Patent-derived content is a second, independent concern. |
| si-Fi / siRNA-Finder, dsCheck | — | — | NOT-USED | Out of scope: long dsRNA in plants / functional genomics. |

## Reference data terms

| Source | Used for | Terms |
|---|---|---|
| GENCODE (EMBL-EBI) | Human/mouse transcripts + UTR spans | Open; cite the release. |
| Ensembl | Rat / cynomolgus cDNA | No-restriction policy; cite the release. |
| **NCBI RefSeq** (annotation release 110) | **Proposed** (Phase 3.5): the transcripts DeepRNAi's readouts are quantified against | NCBI states it "places no restrictions on the use or distribution of the data contained therein"; the FTP README calls it unrestricted public scientific data. No stated attribution requirement. NCBI does caveat that original submitters may hold IP in portions — standard for sequence databases, no worse than GENCODE's position. **Not yet downloaded.** Pin: `.../annotation_releases/9606/110/GCF_000001405.40_GRCh38.p14/`, md5-verified. |
| siSPOTR POTS table | Validation fixture only | siSPOTR is **GPL-licensed**; the precomputed table is a repo artefact. Using it to *validate* our independent reimplementation is not derivation, but this must be recorded. Do not ship the file. **Used 2026-12-03** to validate `thermo.py` against the SPS column (16,384/16,384 exact). The file is **not committed**: tests locate it by path (`$SIRNA_OT_SPS_TABLE`) and skip if absent. |

## Open actions — need human / legal sign-off

1. **bowtie2 GPL-3 conveyance.** Arm's-length subprocess use is sound; shipping the container is a distribution obligation. Also clear bowtie2's four bundled third-party libraries.
2. **Accessibility engine decision.** *Research phase:* use **ViennaRNA `RNAplfold`** now — it is the mature, well-documented option and internal use triggers nothing. *Before shipping:* swap to **EternaFold (BSD-3)**, or rebuild ViennaRNA with `--disable-naview`. **The decision that matters today is not which engine, but that the accessibility adapter has a stable interface with both behind it**, so the swap is a config change. If a stock-built ViennaRNA is ever linked rather than invoked, `--disable-naview` is mandatory.
3. **siDirect freedom-to-operate.** Copyright is fine; **patents were not searched.** Ui-Tei / Naito / University of Tokyo siRNA-design patent families should get an FTO check before the seed-Tm rule reaches a commercial path.
4. **Confirm no NC/ND-licensed data reaches a deliverable.** CMsiRNAdb and the DeepRNAi manuscript are both restricted; the DeepRNAi *dataset* is not.

## Review log

| Date | Reviewer | Change |
|---|---|---|
| 2026-12-02 | (pending human sign-off) | Initial register at Phase 1. |
| 2026-12-02 | (pending human sign-off) | Full licence research pass. Found ViennaRNA `naview.c` non-commercial blocker; corrected DeepRNAi dataset to CC BY 4.0 (usable); reclassified OligoFormer as paid-proprietary with a competing-products bar; added EternaFold as the recommended clean accessibility engine; ruled out NUPACK and LinearFold. |
| 2026-12-03 | (pending human sign-off) | Phase 2. Confirmed ViennaRNA `naview` symbols in a bioconda `libRNA.a` in the wild. Validated thermodynamics against the siSPOTR SPS table by path, without committing it. siDirect remains clean-room: reimplemented from the paper, no source consulted. |
| 2026-12-03 | (pending human sign-off) | **Phase 3.** Ingested the DeepRNAi dataset under CC BY 4.0 with its attribution recorded in code and emitted into every report. Integrated SeedMatchR 2.0.0 as an R subprocess; re-verified MIT on the installed package and noted that `R CMD INSTALL` drops the verbatim `LICENSE.md`. Confirmed empirically that SeedMatchR does not touch AnnotationHub, so no third-party annotation is fetched at runtime. Assessed NCBI RefSeq release 110 terms ahead of Phase 3.5. |
| 2026-12-03 | (pending human sign-off) | **Assessed CellGemma** (DeepMind page, HF model card `google/cellgemma-e4b`, technical report, plus a local briefing doc). **Apache 2.0, ungated, commercially usable** — so unlike AlphaGenome 2 it fails the licence leg of exclusion entirely. Not used anyway: the perturbation enters as an identity, not a reagent, so there is no slot for a guide sequence. **The finding worth keeping is the inversion:** the quantity we actually want — the population-average downstream transcriptome response to the intended target being knocked down — is CellGemma's *required input* (`Mean Global prediction:`), not its output; it predicts the cell-specific *residual from* that prior. That prior is obtainable directly from public genome-scale CRISPRi Perturb-seq (Nadig & Replogle, which covers **HepG2**, one of DeepRNAi's two cell lines) without downloading or licensing a 4.5B-parameter model. |
| 2026-12-03 | (pending human sign-off) | Assessed AlphaGenome 2 (both the DeepMind blog post and the bioRxiv preprint — same work). EXCLUDED: non-commercial API licence, and it models DNA-variant effects on transcription rather than RNA-level knockdown. |
| 2026-12-03 | user decision | **Research phase declared.** Nothing is being supplied to a client, so research-only and non-commercial components may be used now. ViennaRNA/naview and NUPACK moved to RESEARCH-OK; CMsiRNAdb's NC bar lifted (ND still binds). AlphaGenome 2 and OligoFormer stay EXCLUDED on non-licence grounds (wrong layer; competing-products clause). Each RESEARCH-OK component must sit behind an interface with a clean alternative, and results depending on one must be tagged for re-derivation before a deliverable. |
| 2026-12-03 | (pending human sign-off) | Assessed a circulated tool list (siSPOTR, si-Fi, pssRNAit, AttSiOff, SeedMatchR, siRNA-Features). Only AttSiOff was new and actionable; recorded as UNVERIFIED pending a direct read of its licence. Noted that it is an efficacy model with a seed-count off-target filter, not a Level-2 predictor. |
