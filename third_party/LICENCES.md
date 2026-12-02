# Third-party component licence register

Every component that could touch a commercial path is recorded here with its licence and a
clearance decision. `third_party/` itself is git-ignored; this file is tracked.

**Clearance states:** `CLEARED` (commercial use OK) · `BENCHMARK-ONLY` (may not ship) ·
`UNVERIFIED` (must be resolved before shipping) · `NOT-USED`.

| Component | Purpose | Licence | State | Notes |
|---|---|---|---|---|
| `bowtie2` (biocontainers image) | Near-perfect-match transcriptome search (§3.3) | GPL-3.0 | **CLEARED (separate process)** | Invoked as a **separate process in a container**, never linked. GPL obligations do not extend to our code across a process boundary. If bowtie2 is ever statically linked or vendored, this decision must be revisited. |
| `tacazares/SeedMatchR` | Seed-match enrichment in DE results (§5.2) | MIT | CLEARED | Not yet integrated — Phase 3. R package; needs R, which is **not installed** on the current build machine. |
| `vagarwal87/TargetScanTools` | Cross-check our seed site typing (§3.2) | MIT | CLEARED | Not yet cloned. Precomputed TargetScan **database tables** may carry separate terms — verify before using any shipped table. |
| `ml4bio/RNA-FM` | Optional embedding arm (§6.1) | MIT (code) | CLEARED (code) | Pretrained **weights** carry their own provenance and must be logged separately from the code licence. Phase 6+, optional. |
| ViennaRNA (`RNAplfold`) | Target accessibility (§6.1) | Custom (ViennaRNA licence) | **UNVERIFIED** | Free for academic use; **commercial terms unconfirmed**. A permissively-licensed folding fallback must sit behind the same interface before shipping. Phase 4. |
| `lulab/OligoFormer` | Efficacy + off-target filter | Non-commercial restriction reported | **BENCHMARK-ONLY** | Must not enter the commercial path until the licence is verified in writing. |
| DeepRNAi | Transcriptome-wide benchmark | Proprietary | **NOT-USED** | Preprint read for benchmark *design* only. No code, no weights, no data. |
| si-Fi / siRNA-Finder | — | — | **NOT-USED** | Out of scope: long dsRNA in plants. |
| dsCheck | — | — | **NOT-USED** | Out of scope: long-dsRNA functional genomics. |

## Reference data terms

Reference *data* carries terms independently of code:

| Source | Used for | Terms |
|---|---|---|
| GENCODE (EMBL-EBI) | Human/mouse transcripts + UTR spans | Open; underlying Ensembl/Havana annotation is freely redistributable. Cite the release. |
| Ensembl | Rat / cynomolgus cDNA | Ensembl data is released under a no-restriction policy; cite the release. |

## Review log

| Date | Reviewer | Change |
|---|---|---|
| 2026-12-02 | (pending human sign-off) | Initial register created at Phase 1. bowtie2 process-boundary rationale recorded; ViennaRNA flagged UNVERIFIED. |

> **Open action:** the bowtie2 GPL rationale and the ViennaRNA commercial question both need a human
> sign-off before anything ships. They are engineering judgements recorded here, not legal advice.
