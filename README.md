# sirna-offtarget

Hybridisation-dependent siRNA off-target prediction.

> **Picking this up in a new session? Read [HANDOFF.md](HANDOFF.md) first.**

| Level | Question | Status |
|---|---|---|
| 1 | Could the guide bind an unintended transcript? | **Phase 1 — built.** Deterministic. No ML. |
| 2 | Of those candidates, which transcripts measurably fall? | **Phase 3 — labels built.** Baselines not yet scored against them. |
| 3 | Does that silencing change a pathway or phenotype? | Out of scope. |

Level 1 over-produces by design. The commercial value is in **cutting the candidate
list at a fixed, high recall of true off-targets** — that is Level 2's job, and nothing
in this repo does it yet.

## Status

Reference acquisition + pinning, the enumeration engine, the three baselines every later
model is measured against, the validation harness that will judge them, and **Level-2
labels**. No features, no models yet.

### Phase 3: the label strategy changes the answer

Four label strategies behind one interface, switched by one line of config, with a
sensitivity report showing how far conclusions move between them. On DeepRNAi (240
siRNAs, 1,844,382 measured rows) they move a long way: DE-count and seed-enrichment rank
the same compounds at Spearman **ρ = −0.145** and share **0 of 20** shortlisted
compounds.

That is not noise. SIDP492 silences **2,031** transcripts with a seed odds ratio of 1.17
— cytotoxicity, not hybridisation. SIDP1173 silences **66** with an odds ratio of **24**.
Since every feature this pipeline computes is a hybridisation feature, a DE-count label
would ask the model to predict something it cannot see. See
**[docs/phase3_labels.md](docs/phase3_labels.md)**.

**Chemistry is a compound identity key, not a feature.** A single GNA nucleotide at
antisense position 7 can abolish off-target effects while potency is maintained (Egli,
Schlegel & Manoharan, *RNA* 29(4):402–414, 2023), so two records with one 21-mer can
carry opposite labels. DeepRNAi has 240 siRNA ids on 227 sequences, and one pair sharing
a 23-mer, cell line and format differs only in chemistry: 74 transcripts silenced versus
**zero**. The loader keys identity on (sequence, chemistry, format) and **refuses to
load** a dataset where same-sequence records disagree with no chemistry recorded.

The harness is built *before* the first model, deliberately (§6.3). It refuses to emit a
headline metric without a confidence interval and a stated split type, and its power
check corrects the build prompt: demonstrating ρ≈0.45 needs **41** held-out compounds
for 80% power, not the 20–30 stated. See
**[docs/validation_harness.md](docs/validation_harness.md)**.

**Validated end-to-end on the full human transcriptome** (GENCODE v50): 382,428
transcripts, 357,575 3′ UTRs. One-off reference cost ~25 min; marginal cost ~4.3 min per
compound across both strands. The exhaustive near-match search is viable at full
`-a` exhaustiveness — no narrowing of §3.3 needed. See **[docs/phase1_results.md](docs/phase1_results.md)**.

## Quick start

```bash
uv venv --python 3.11
uv pip install -e ".[dev]"

.venv/Scripts/python -m pytest              # all tests
.venv/Scripts/python -m pytest -m "not docker"   # no daemon needed
```

Tests marked `docker` need a running daemon and pull a digest-pinned bowtie2 image.

## Two modes

Switching from public to client data is a config change and nothing else (`§0`).

| Mode | File | Data |
|---|---|---|
| A — now | `config/mode_public.yaml` | Public references, local disk |
| B — later | `config/mode_client.yaml` | Client's own AWS account |

Mode B deliberately fails to load until its bucket is filled in, so client artefacts can
never be silently written to a local disk. No credentials live in config: they come from
the ambient AWS credential chain.

## What is pinned

Nothing resolves to "latest" — the config validator rejects the string outright.

| Species | Source | Release | Assembly |
|---|---|---|---|
| human | GENCODE | 50 | GRCh38 |
| mouse | GENCODE | M38 | GRCm39 |
| rat | Ensembl | 116 | GRCr8 |
| cynomolgus | Ensembl | 116 | Macaca_fascicularis_6.0 |

bowtie2 is pinned by **image digest**, not tag, because a tag can be re-pushed.

## The two enumeration routes

**Seed route** (`enumerate/seed.py`) — canonical seed-complement sites in 3' UTRs,
typed `8mer` / `7mer-m8` / `7mer-A1` / `6mer` by the TargetScan convention. Pure
functions, no I/O, tested against hand-worked examples.

**Near-match route** (`enumerate/align.py`) — the full guide against whole transcripts
via bowtie2, with `--nofw` so every hit is a genuine complementary site rather than an
incidental sequence identity.

Both strands are assessed separately. Where a passenger sequence is not supplied we fall
back to `reverse_complement(guide)` and **record that we did** — real duplexes carry
overhangs and strand-specific chemistry, so the fallback is an approximation that a
report must be able to disclose.

### Alignment geometry is kept, not collapsed

Treating mismatch *count* as sufficient is an explicit anti-pattern. Every candidate
carries:

- **mismatch position and identity**, in **guide 5'→3' coordinates**. bowtie2 reports
  reverse-strand hits in alignment space, which runs 3'→5' along the guide; reporting
  those numbers directly would mirror every position, making a seed-region mismatch look
  like a 3'-end one. `align.py` re-maps them.
- **G:U wobbles, separately from mismatches, named by which strand carries the G.**
  bowtie2 has no concept of wobble pairing, so these arrive as ordinary mismatches and
  are reclassified. It still *charges* them as mismatches, so the score budget carries a
  configurable wobble allowance — without it, wobble-rich real off-targets fall below
  threshold and are never reported at all.
- **bulges, by the strand they sit on.** Penso-Dolfin et al. (2026) found target-side
  bulges over-represented among real off-targets relative to guide-side ones, so merging
  the two would discard discriminating signal.

## Reproducibility

The same input regenerates a byte-identical artefact, and this is tested rather than
asserted — including end-to-end through the real aligner.

Enforced by: LF endings everywhere, sorted-key JSON, one fixed float format, explicit
column order, a total sort on the candidate table, single-threaded alignment with a
fixed seed, and atomic writes.

The manifest has **two identities**, and conflating them would break this:

- `content_hash` covers only what determines the result — species, source, release,
  assembly, role, SHA256. Re-downloading the same release, or using a mirror, must not
  change it.
- `retrieved_utc` and `url` are provenance: recorded and auditable, but not part of the
  identity.

Downstream artefacts cite `content_hash`. Every run also writes a provenance JSON with
the pipeline commit, **whether the working tree was dirty**, parameters, seeds and the
candidate-table hash.

## Layout

Follows the build prompt's layout. Three modules were added that it did not name:

| Added | Why |
|---|---|
| `canonical.py` | Byte-identical output is a property of *how* files are written; centralised so no module can quietly break it. |
| `nucleic.py` | Sequence primitives. Named to avoid collision with the Phase-4 `features/sequence.py`. |
| `refdata/extract.py`, `enumerate/run.py` | 3' UTR extraction and orchestration. Keeps `seed.py` and `align.py` free of I/O and config so they stay directly unit-testable. |
| `labels/records.py`, `labels/dataset.py` | §5 names `de.py`, `seed_enrichment.py` and `assemble.py` but no type for what a compound and a measurement *are*. Identity (sequence + chemistry + format) and the load-time refusals need one place, or every strategy re-decides them. |
| `labels/sensitivity.py` | §5's acceptance criterion asks for a sensitivity report; this is it. |
| `labels/deeprnai.py`, `labels/seedmatchr.R` | Dataset and tool adapters, kept at the edge so §7's rule holds — either can be swapped without touching the strategies. |

## Known gaps

- **3' UTR extraction works for GENCODE only.** GENCODE `pc_transcripts` headers carry
  explicit `UTR3:` spans; Ensembl cDNA FASTA does not, so rat and cynomolgus need GTF
  parsing. Raises `NotImplementedError` with that explanation rather than returning an
  empty result. The near-match route works for all four species today.
- **The baselines have not been scored against the new labels.** DeepRNAi's readouts
  are NCBI RefSeq v110 accessions and our reference is GENCODE v50. Mapping between them
  was measured and rejected: only **81.5%** of readouts would be scored against a
  byte-identical 3' UTR, and 703 `XM_` accessions are unmappable in principle. The fix
  is to fetch RefSeq release 110 directly, where all 9,189 resolve. Not done.
- **The DeepRNAi seed annotation used in the report is the dataset's own**, labelled as
  third-party in the artefact. Our seed route agrees with SeedMatchR on all four
  canonical site classes (asserted in tests), but has not been run against this data.
- **The siDirect 21.5 °C threshold has not been re-derived.** It comes from Freier 1986
  parameters; we compute Tm with Xia 1998, a different scale. Ranking is unaffected; the
  binary verdict carries the caveat into every report until it is refitted.
- **POTS percentile conversion is missing.** Ranking works on the raw score; the
  human-readable percentile needs the seed route over all 16,384 7-mers (~41 CPU-hours).
- **`third_party/LICENCES.md` has two open questions** needing human sign-off: the
  bowtie2 GPL process-boundary rationale, and ViennaRNA's commercial terms.

## Principles this repo is held to

1. Rows are not samples — splits are at compound or project level, never random rows.
2. A batch-only negative control is mandatory and appears in every evaluation.
3. Enumeration is deterministic, never dressed up as ML.
4. Everything versioned and reproducible.
5. Licence-check every third-party component before it touches a commercial path.
