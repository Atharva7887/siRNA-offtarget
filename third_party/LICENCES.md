# Third-party component licence register

Every component that could touch a commercial path is recorded here with its licence and
a clearance decision. `third_party/` itself is git-ignored; this file is tracked.

**Clearance states:** `CLEARED` (commercial use OK) · `CONDITIONAL` (OK only under a
stated condition) · `BENCHMARK-ONLY` (may not ship) · `EXCLUDED` (do not use) ·
`UNVERIFIED` (must be resolved before shipping) · `NOT-USED`.

> Researched 2026-12-02 by reading LICENSE files directly rather than summary pages.
> **None of this is legal advice.** Items marked for sign-off need a lawyer.

## Register

| Component | Purpose | Licence | State | Notes |
|---|---|---|---|---|
| `bowtie2` | Near-perfect-match search (§3.3) | **GPL-3.0** | **CONDITIONAL** | Invoked as an unmodified binary in a container, never linked. Running it that way does not make our code a derivative work. **But shipping the container to a client is *conveying* it** under GPL-3 §4/§6, which obliges us to pass on the licence text and corresponding source for that exact version. Needs sign-off before any container ships. Bundled `third_party/libsais`, `simde`, `sse2rvv`, `cpuid.h` are **NOT VERIFIED**. |
| **EternaFold** | Target accessibility — **recommended** | **BSD-3-Clause** | **CLEARED** | The only unambiguously clean option found. No commercial carve-out, no contact-the-author step. Caveat: does not expose RNAplfold-style local accessibility out of the box, so it needs the most adapter work behind our interface. Parameter files are not separately licensed — inferred covered by the repo LICENCE. |
| ViennaRNA (`RNAplfold`) | Target accessibility (§6.1) | Bespoke notice, **no SPDX ID**; Debian classifies `non-free` | **CONDITIONAL** | Commercial use *is* expressly granted, but two clauses bite: no redistribution "for any fee other than media costs", and "if you want to include this software in a commercial product, please contact the authors". Hosted use is probably within the grant; **shipping it to the client is the part that needs written clearance.** No commercial licensing desk, price or email exists publicly. |
| ↳ ViennaRNA `naview.c` | (bundled) | **Non-commercial only** (Bruccoleri 1988) | **BLOCKER — mitigated** | *"Copying… permitted provided that the copies are not made for commercial purposes."* **It is linked into `libRNA` by default.** A stock-built RNAplfold therefore contains non-commercial code. **Mitigation: build with `./configure --disable-naview`.** If we use ViennaRNA at all, this flag is mandatory and must be verified in the built binary. **Confirmed in the wild, 2026-12-03:** the bioconda package `viennarna-2.4.7-py27_2` on the team's RunPod pod ships `libRNA.a` **containing naview symbols**. The `RNAplfold` binary itself showed none (static linking pulls only used symbols), so that binary looks clean — but anything linking that `libRNA.a` would pull non-commercial code in. Do not reuse that environment for a commercial path without rebuilding. |
| RNAstructure | Accessibility fallback | **GPL-2.0** | CONDITIONAL | Second-cleanest. Fine as a separate process; a problem if linked or if we distribute modified source. |
| LinearFold / LinearPartition | Accessibility fallback | Bespoke — **verbatim clone of the ViennaRNA notice** | **NOT A FALLBACK** | Carries *exactly* the ViennaRNA ambiguity we would be trying to escape. LinearPartition does compute base-pair probabilities, which is tempting — but it is not licence-clean. |
| NUPACK | Accessibility fallback | Non-commercial academic only | **EXCLUDED** | Three independent blockers: non-commercial only; an explicit ban on web applications/GUIs; and termination unless a paid subscription is active. |
| `tacazares/SeedMatchR` | Seed-enrichment label (§5.2) | MIT | CLEARED | Not yet integrated — Phase 3. Needs R, **not installed** on the current build machine. |
| `vagarwal87/TargetScanTools` | Cross-check site typing (§3.2) | MIT | CLEARED | Not yet cloned. Precomputed TargetScan **database tables** may carry separate terms — verify before using any shipped table. |
| `mrichter0/siRNA-Features` | Chemistry features (§6.1) | **MIT** | CLEARED | Circulating claim verified on all three points: MIT ✓, AutoGluon notebooks ✓, updated 2026-05-06 ✓. Paper: IJMS 26(14):6795, CC BY 4.0. Repo mixes code with third-party-derived data (raw counts, PDB 4f3t structures, force-field inputs) under one LICENCE; the MIT grant covers only what the author wrote. |
| **DeepRNAi benchmark** | Held-out validation anchor | **CC BY 4.0** | **CLEARED** | **Both our build prompt and the circulating summary were wrong.** Dataset verified by direct count: **1,844,382 rows, 240 distinct siRNAs**. Repo LICENSE.md is CC BY 4.0 — commercial use and derivatives permitted with attribution. |
| ↳ DeepRNAi *manuscript* | — | CC-BY-NC-ND 4.0 | BENCHMARK-ONLY | This is the source of the NC-ND confusion: it attaches to the **paper**, not the data. Do not lift its text, tables or figures into a client deliverable — cite it. |
| ↳ DeepRNAi *model/weights* | — | Proprietary, not released | NOT-USED | Only prediction columns from reduced models ship in the CSV. |
| siDirect 2.0 rule (§4.1) | Seed-Tm baseline | **No licence stated anywhere** | **REIMPLEMENT ONLY** | No Perl source is publicly distributed. The paper's availability section has no `License:` field, only *"Any restrictions to use by non-academics: Contact license@RNAi.jp"*. A paid commercial product (siDirectPlus) exists, so the authors do assert rights over something. The **paper** is CC BY 2.0, and algorithms/thresholds are not copyrightable — clean-room reimplementation from the paper is the standard low-risk route, which is what §4.1 already requires. |
| **AlphaGenome 2** (DeepMind) | Proposed: expression context (§6.1) | **Non-commercial research** via API; commercial only in **private preview** via Google Cloud | **EXCLUDED — wrong layer anyway** | Two independent blockers. **(1) Licence:** the API is "available today for non-commercial research"; commercial research is private-preview only, with an express-interest form and no published terms. Also "intended for research use only." Our client is a CDMO — commercial. **(2) Fit:** it is a DNA-sequence → regulatory-activity model (1 Mb input, conditioned on cell type; outputs expression, chromatin accessibility, histone marks, methylation). It models how DNA *variants* change transcription. It says nothing about RNA hybridisation, 3′ UTR seed silencing, transcript degradation or knockdown — the blog post and abstract do not mention siRNA, miRNA seeds, 3′ UTRs or RNA stability at all. The one adjacent use is **expression context** (which transcripts are present in the assayed system), and we get that far better from the client's own control RNA-seq in Mode B. bioRxiv 2026.11.11.765857 is **CC-BY-NC** — do not lift text or figures into a deliverable. |
| `lulab/OligoFormer` | — | **Paid proprietary** (© Tsinghua Univ.) | **EXCLUDED** | Reported as "non-commercial"; the reality differs. Commercial use is permitted **only "subject to payment"**, price unpublished, and restrictions prohibit using it "to develop competing products" — which an off-target prediction service plausibly is. PRC law, Beijing venue. Recommend excluding entirely rather than negotiating. |
| CMsiRNAdb | Chemistry reference | CC-BY-NC-ND 4.0 | **BENCHMARK-ONLY** | BMC Bioinformatics, Jan 2026. 43,153 sequences from **90 patents**, 36 modification types. **NC-ND blocks commercial use and derivatives.** Also note it measures *on-target silencing efficiency*, not off-target effects, so its relevance is the chemistry vocabulary, not the label. Patent-derived content is a second, independent concern. |
| si-Fi / siRNA-Finder, dsCheck | — | — | NOT-USED | Out of scope: long dsRNA in plants / functional genomics. |

## Reference data terms

| Source | Used for | Terms |
|---|---|---|
| GENCODE (EMBL-EBI) | Human/mouse transcripts + UTR spans | Open; cite the release. |
| Ensembl | Rat / cynomolgus cDNA | No-restriction policy; cite the release. |
| siSPOTR POTS table | Validation fixture only | siSPOTR is **GPL-licensed**; the precomputed table is a repo artefact. Using it to *validate* our independent reimplementation is not derivation, but this must be recorded. Do not ship the file. **Used 2026-12-03** to validate `thermo.py` against the SPS column (16,384/16,384 exact). The file is **not committed**: tests locate it by path (`$SIRNA_OT_SPS_TABLE`) and skip if absent. |

## Open actions — need human / legal sign-off

1. **bowtie2 GPL-3 conveyance.** Arm's-length subprocess use is sound; shipping the container is a distribution obligation. Also clear bowtie2's four bundled third-party libraries.
2. **Accessibility engine decision.** Recommend **EternaFold (BSD-3)** over ViennaRNA, accepting more adapter work in exchange for removing an entire licence problem. If ViennaRNA is used anyway, `--disable-naview` is **mandatory**, not optional.
3. **siDirect freedom-to-operate.** Copyright is fine; **patents were not searched.** Ui-Tei / Naito / University of Tokyo siRNA-design patent families should get an FTO check before the seed-Tm rule reaches a commercial path.
4. **Confirm no NC/ND-licensed data reaches a deliverable.** CMsiRNAdb and the DeepRNAi manuscript are both restricted; the DeepRNAi *dataset* is not.

## Review log

| Date | Reviewer | Change |
|---|---|---|
| 2026-12-02 | (pending human sign-off) | Initial register at Phase 1. |
| 2026-12-02 | (pending human sign-off) | Full licence research pass. Found ViennaRNA `naview.c` non-commercial blocker; corrected DeepRNAi dataset to CC BY 4.0 (usable); reclassified OligoFormer as paid-proprietary with a competing-products bar; added EternaFold as the recommended clean accessibility engine; ruled out NUPACK and LinearFold. |
| 2026-12-03 | (pending human sign-off) | Phase 2. Confirmed ViennaRNA `naview` symbols in a bioconda `libRNA.a` in the wild. Validated thermodynamics against the siSPOTR SPS table by path, without committing it. siDirect remains clean-room: reimplemented from the paper, no source consulted. |
| 2026-12-03 | (pending human sign-off) | Assessed AlphaGenome 2 (both the DeepMind blog post and the bioRxiv preprint — same work). EXCLUDED: non-commercial API licence, and it models DNA-variant effects on transcription rather than RNA-level knockdown. |
