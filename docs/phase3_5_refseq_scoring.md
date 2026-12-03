# Phase 3.5 — RefSeq reference, and the first scoring on measured knockdown

Phase 3 built labels. This phase connects them to the enumeration engine, so the three
Phase-2 baselines are finally measured against **real silencing** rather than against
published predictions or synthetic data.

```bash
sirna-ot fetch   --species human_refseq
sirna-ot extract --species human_refseq
sirna-ot score   --label-strategy transcript_level --report reports/baseline_scores_deeprnai.json
```

---

## 1. Why RefSeq, and not a mapping onto GENCODE

DeepRNAi reports expression for transcripts identified by **NCBI RefSeq v110**
accessions. Our production reference is **GENCODE v50**. Something had to bridge them.

Mapping was investigated and **rejected on measurement**, not on taste:

| route | readouts resolved | share of 9,189 |
|---|---|---|
| `gencode.v50.metadata.RefSeq`, exact version | 8,453 | 92.0% |
| `gencode.v50.metadata.RefSeq`, version-stripped | 8,474 | 92.2% |
| …of those, with a **byte-identical 3' UTR** | **7,487** | **81.5%** |
| gene symbol | 9,087 "resolved" | unusable — 260,810 candidate transcripts, mean 28.7 per symbol |
| **RefSeq 110 directly** | **9,189** | **100%** |

Mapping would have scored roughly **one readout in five against a different 3' UTR from
the one whose expression was measured**, while the label stayed attached. 215 of the
mapped pairs share under half their distinct 7-mer seed sites. The 703 `XM_` accessions
(NCBI Gnomon predictions) have no GENCODE counterpart in principle — `metadata.RefSeq`
contains only `NM_` and `NR_`, so no metadata file will ever fix them.

**Measured outcome of taking RefSeq directly: 9,181 of 9,189 readouts (99.91%) have a
3' UTR.** The 8 exceptions have a CDS running to the final base, so their 3' UTR is
empty rather than undefined; they are excluded from seed scoring and remain available to
the full-transcript near-match route (§3.3).

GENCODE v50 remains the **production** reference. RefSeq 110 is **dataset-scoped** — it
exists so this one benchmark is scored against the transcripts it actually measured.

### Pinning

```
https://ftp.ncbi.nlm.nih.gov/genomes/all/annotation_releases/9606/110/GCF_000001405.40_GRCh38.p14/
```

Nothing resolves to "latest". Note that the release number alone is **not** a pin — the
same annotation release is published under several assembly accessions — so
`SpeciesRef` requires `refseq_accession` and `taxon_id` and refuses a config without
them. Both files are md5-verified against the published `md5checksums.txt`:

| file | size | md5 |
|---|---|---|
| `..._rna.fna.gz` | 126.8 MiB | `a3306ec93f9b166dd370fe436d671db1` |
| `..._rna.gbff.gz` | 446.8 MiB | `e890fa7679493f8454fe7c93b5ce6262` |

### Why the 447 MiB flat file rather than the 57 MiB GFF

The GenBank flat file states `CDS 71..4495` in **transcript** coordinates, so the 3' UTR
is a substring operation — exactly the property that makes GENCODE's `pc_transcripts`
headers authoritative. The genomic GFF gives *genomic* coordinates, needing exon
arithmetic that is wrong for records carrying indels or poly-A relative to GRCh38.

That is not hypothetical. Extraction over all **177,816** RefSeq transcripts reports
**zero** length disagreements between the flat file and the FASTA. The GFF route
disagrees for 118 of DeepRNAi's readouts alone. The extra 390 MiB buys correctness on a
one-off cached extraction, and the extractor refuses to place a CDS span on a sequence of
a different length rather than producing a confidently shifted UTR.

---

## 2. Our seed route, cross-checked against a third-party annotation on real data

DeepRNAi ships its own `best_match_type` column. Comparing it with our Phase-1 seed route
over 289,748 (guide, transcript) pairs is the first time our enumeration has been checked
against anyone else's annotation of real transcripts.

| their `best_match_type` | our best class | n |
|---|---|---|
| Other | none | 202,332 |
| UTR3 6mer seed | 6mer | 28,518 |
| UTR3 7mer_m8 seed | 7mer-m8 | 17,769 |
| UTR3 7mer_A1 seed | 7mer-A1 | 13,451 |
| UTR3 8mer seed | 8mer | 8,590 |
| NPM (15mer) | none | 5,081 |
| **UTR3 7mer_A1 seed** | **7mer-m8** | **4,532** |
| NPM (15mer) | a seed class | 9,127 |
| On target | either | 40 |
| everything else | | < 150 |

**We miss nothing they find: "they find a site, we find none" is exactly 0.** The
differences are reporting conventions, not detection:

- **9,127 NPM/on-target rows.** Their column is a *best* match with near-perfect matches
  outranking seed sites, so a transcript carrying both is labelled `NPM (15mer)`. We
  report the seed site, which is the seed route's job; the near-perfect match is the
  near-match route's (§3.3).
- **4,532 cases where they say 7mer-A1 and we say 7mer-m8.** A transcript can carry both
  at different positions. We rank 8mer > 7mer-m8 > 7mer-A1 > 6mer, the TargetScan
  efficacy order, which is also SeedMatchR's precedence. The asymmetry (4,532 one way,
  3 the other) says this is a systematic convention difference.

**None of this reaches the POTS baseline**, which consumes the per-class *count vector*,
not a single best class. The collapse to one class exists only for this comparison.

Separately, our four site motifs are asserted equal to SeedMatchR 2.0.0's in
`tests/test_labels.py`.

---

## 3. POTS against measured knockdown

2,084,087 (guide, transcript) pairs enumerated in 26 s — 227 guides × 9,181 readout
transcripts, 569,782 pairs carrying at least one seed site.

### The site-class hierarchy is monotone, as the POTS weights assume

Down-call rate per (compound, condition, transcript), after dropping on-target rows and
combining synthesis replicates (1,827,919 rows, 2.53% positive):

| best site class on the transcript | n | down-rate | POTS weight |
|---|---|---|---|
| none | 1,337,901 | **1.70%** | — |
| 6mer | 181,744 | **3.02%** | 3.6 |
| 7mer-A1 | 95,969 | **4.34%** | 6.6 |
| 7mer-m8 | 141,110 | **5.65%** | 7.7 |
| 8mer | 71,195 | **8.22%** | 14.6 |

The ordering the published weights encode is reproduced by measured silencing, in the
right order, with no fitting. A transcript carrying any seed site is **2.82×** more
likely to be called down than one carrying none.

This is the first independent confirmation in this project that the Phase-2 POTS
reimplementation is measuring something real. Phase 2 validated it against *published
predictions* (inter-guide ratios within +1.8%/−2.8%); this validates the mechanism it
rests on against *measured knockdown*.

### Transcript-level AUROC, per held-out project

Project-disjoint is the headline split (§6.3); `target_gene_name` is the declared project
proxy.

| project | n rows | compounds | AUROC | down-rate |
|---|---|---|---|---|
| TRUB1 | 97,718 | 12 | **0.782** | 1.77% |
| SLC29A1 | 33,340 | 5 | **0.722** | 7.10% |
| EIF1AX | 639,035 | 84 | 0.680 | 1.97% |
| EDEM2 | 400,898 | 54 | 0.620 | 3.97% |
| INHBE | 97,726 | 12 | 0.620 | 2.43% |
| NCL | 338,295 | 44 | 0.611 | 1.96% |
| SULT1A4 | 97,731 | 12 | 0.607 | 1.60% |
| ZHX2 | 54,526 | 7 | 0.585 | 1.72% |
| APOC1 | 68,650 | 10 | 0.541 | 3.14% |
| **pooled** | **1,827,919** | **227** | **0.636** | 2.53% |

Real, consistently better than chance in every project, and nowhere near good enough to
ship on its own. That is the expected shape for a deterministic rule with no model behind
it, and it sets the bar a Phase-5 model has to clear.

**AUROC is reported here as a diagnostic, not as the headline.** §10 is explicit that at
the high-recall operating point that matters, candidate reduction at fixed recall is the
number. That number is in §4, and it is the uncomfortable part.

---

## 4. Through the §6.3 harness — and the number that matters

Project-disjoint holdout, 2 held-out projects, 100 cluster-bootstrap resamples,
transcript-level labels, 1,829,111 instances.

| scorer | AUROC [95% CI] | avg precision | **retention @ 90% recall** |
|---|---|---|---|
| `sispotr_pots` | 0.631 [0.540, 0.722] | 0.081 [0.038, 0.202] | **1.000 [1.000, 1.000]** |
| `batch_only_control` | **0.661 [0.500, 0.723]** | 0.064 [0.057, 0.071] | 0.654 [0.486, 1.000] |
| `sidirect_seed_tm` | 0.536 [0.415, 0.720] | 0.058 [0.058, 0.090] | 0.931 [0.794, 1.000] |
| `sidirect_full` | identical to the row above — see §5 | | |

Three things have to be said plainly.

**1. The batch-only control is not beaten.** Its AUROC point estimate (0.661) is *higher*
than POTS's (0.631), and the confidence intervals overlap almost completely. On this
split, experimental structure alone — effectively just "HepG2 or Huh7" — accounts for as
much apparent performance as the mechanistic score. This is principle 2 doing exactly the
job it exists for. **We cannot claim POTS beats the floor on this dataset**, and any
report that quoted POTS's 0.631 without the control's 0.661 beside it would be
misleading.

**2. Candidate reduction at 90% recall is 1.000 — no reduction at all.** §10 names this
"the commercial number", and for the seed route on a raw DE label it is zero. That is not
a tuning problem; it is arithmetic, and §5 below gives the reason.

**3. The harness refuses to let any of this read as evidence.** It reports
`UNDERPOWERED: 9 held-out projects give 20% power to detect rho=0.45; 41 are needed for
80%. The smallest rho detectable at 80% power here is 0.84.` The power check (which
already corrected the build prompt's 20–30 to 41) is being applied to the project count,
which is the stricter and correct reading of "held-out projects".

### Why retention is exactly 1.000

| | n | share |
|---|---|---|
| rows | 1,827,919 | |
| positives (called down) | 46,228 | 2.53% |
| rows with **no** canonical seed site (POTS = 0) | 1,337,901 | 73.2% |
| **positives with no canonical seed site** | **22,753** | **49.2% of all positives** |

**Roughly half of every measurably downregulated transcript carries no canonical seed
site at all.** So the maximum recall reachable while discarding even one zero-scoring
candidate is **50.8%**. A 90% recall target therefore forces every zero-score row to be
kept, and retention is 1.000 by construction, for any seed-only score whatsoever.

What the seed route *can* do, below that ceiling:

| recall target | candidates that must be kept |
|---|---|
| 50% | **26.4%** |
| 60% | 54.2% |
| 70% | 68.2% |
| 80% | 78.7% |
| 90% | 90.0% |

A 3.8-fold candidate reduction at 50% recall is a real result. It is also not the product
the client was promised, which is reduction at *high* recall, because missing a real
liability is the costly error.

### The reading that matters for Phase 4-5

That 49.2% is not evidence of a seed-independent silencing mechanism waiting to be
modelled. A transcript is "positive" here if it clears a fold-change and FDR cut-off, and
Phase 3 already showed what that label mostly contains: SIDP492 silences 2,031
transcripts at a seed odds ratio of 1.17 — cytotoxicity, not hybridisation. A
hybridisation-based score is being asked to recover transcripts that did not fall by
hybridisation, and no amount of model capacity fixes that.

So the recall ceiling is a **label problem before it is a feature problem**, and it
points at three things in order:

1. **Score against a mechanism-specific label.** Phase 3 built `seed_enrichment` for this
   reason and the §5 spec calls it preferred. These numbers are against
   `transcript_level`, the strategy §5.4 itself flags as the "highest risk of
   self-deception".
2. **Run the near-match route**, so hybridisation events that are not canonical 3' UTR
   seed sites — the near-perfect matches DeepRNAi labels `NPM (15mer)` — are scored at
   all. They currently contribute nothing.
3. **Only then add features and a model.** Capacity is not the binding constraint here;
   the target is.

---

## 5. Two honest limitations in this scoring

### The batch-only control has one bit of information

Principle 2 requires the batch-only negative control in every evaluation, and it is
present. But of the six features it is configured with, DeepRNAi supplies a real value
for exactly **one**:

| feature | value available |
|---|---|
| `cell_system` | ✅ hepg2 / huh7 |
| `dose_band`, `timepoint`, `platform` | ❌ constant `<unrecorded>` |
| `experiment`, `batch` | ❌ absent from `Condition` entirely |

So the control can only ask "do HepG2 transcripts fall more often than Huh7 ones". It
remains a valid leakage detector — a high score would still mean experimental structure
alone predicts the label — but **"POTS beats the batch-only control" is a weaker
statement here than it would be on a dataset that recorded its batches.** Do not quote it
as though the control were well-equipped.

### siDirect is being judged on the wrong unit, and without its specificity half

Two separate problems, both worth stating rather than burying:

1. **siDirect's seed-Tm rule makes a compound-level claim** ("this guide has a sticky
   seed"), so against transcript-level labels it predicts a constant within each compound
   and scores near 0.5 by construction. That is not evidence against siDirect; it is
   evidence that the unit is wrong. Its natural evaluation is against the compound-level
   label strategies.
2. **Without near-match geometry, `sidirect_full` degenerates to `sidirect_seed_tm`.**
   The full rule scores `1000 × (specificity-window mismatches) + Tm`; with
   `mismatch_positions = None` the first term is 0 and the two scorers become identical
   under two names, so any agreement between them is tautological. The benchmark emits
   this as a warning rather than letting two identical rows look like corroboration.

Fixing (2) needs the near-match route (§3.3) over the RefSeq readout transcripts —
a bowtie2 index over 9,181 transcripts and 227 guides across both strands. Not done.

---

## 6. What this leaves open

- **Near-match route over the readout transcripts**, to make siDirect's specificity half
  real and to supply the mismatch geometry Phase 4 features want.
- **Compound-level scoring run**, so siDirect is judged on its own unit.
- **Our own seed annotation in the Phase-3 sensitivity report.** It still uses DeepRNAi's
  supplied column; now that the enumeration exists, `InternalSeedAnnotator` can replace
  it, and `SeedMatchRAnnotator` can be run on the pod as a third cross-check.
- **Dose.** DeepRNAi records none, so nothing here conditions on it.
