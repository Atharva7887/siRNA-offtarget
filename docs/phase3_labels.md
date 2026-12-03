# Phase 3 — label construction (§5)

Four label strategies behind one interface, and the sensitivity report that shows how
far conclusions move between them. This is the first phase to touch **measured
knockdown**; everything before it was validated against published predictions or
synthetic data.

```bash
sirna-ot labels --split test --report reports/labels_sensitivity_deeprnai_test.json
sirna-ot labels --split all  --report reports/labels_sensitivity_deeprnai_all.json
```

Switching strategy is one line of `config/default.yaml`:

```yaml
labels:
  strategy: seed_enrichment    # de_count | seed_enrichment | binary | transcript_level
```

---

## 1. The headline result: the strategy choice changes the answer completely

Run on the full DeepRNAi dataset (240 siRNAs, 1,844,382 rows), ranking the same 251
(compound, condition) units:

| | Spearman ρ | top-20 shortlist overlap |
|---|---|---|
| DE-count vs **seed-enrichment** | **−0.145** | **0 / 20** |
| DE-count vs transcript-level | +0.991 | 19 / 20 |
| DE-count vs binary | +0.773 | 5 / 20 |
| seed-enrichment vs transcript-level | −0.120 | 0 / 20 |

On the held-out, target-disjoint test split the separation is even cleaner: ρ = **−0.052**,
**0/20** overlap. Independently recomputed with pandas, not reusing `sirna_ot` code, and
it reproduces to four significant figures.

**DE-count and seed-enrichment are not two views of one quantity. They are two different
measurements, and they disagree about which compounds are the problem.**

Two units make the mechanism concrete (HepG2, full dataset):

| Compound | transcripts down | DE-count excess | seed odds ratio |
|---|---|---|---|
| SIDP492 | **2,031** | +1,775 | 1.17 |
| SIDP1173 | 66 | −190 | **24.0** |

SIDP492 silences two thousand transcripts with essentially no seed enrichment — that is
not hybridisation-dependent off-target silencing, it is general cytotoxicity or
transfection stress. SIDP1173 silences sixty-six with a 24-fold seed enrichment — a
small, sharply mechanism-specific signature. A DE-count label ranks SIDP492 worst and
SIDP1173 as cleaner than average. A seed-enrichment label does the opposite.

### Why this matters for the model, not just for the report

Phases 1 and 2 enumerate and score **hybridisation** events — seed complements, near
matches, mismatch geometry. Those features can only predict a label that is itself
driven by hybridisation. Train on DE-count and the features are largely predicting
cytotoxicity they cannot see; the model will look like a failure for a reason that has
nothing to do with the model.

This is the empirical backing for §5's one-word preference ("Seed-enrichment
(preferred)"), and it is why the strategy is config rather than a hardcoded choice.

---

## 2. The four strategies

All four produce a `LabelSet` with the same shape, and the labelling unit is a
**(compound, condition) pair** — never a compound alone. See §4.

| Strategy | Unit | Value |
|---|---|---|
| `de_count` (§5.1) | compound × condition | transcripts down, as an **excess** over the expression-matched background |
| `seed_enrichment` (§5.2) | compound × condition | Mantel-Haenszel **log odds ratio** of being called down given a seed match, stratified by baseline expression |
| `binary` (§5.3) | compound × condition | either of the above, thresholded — wraps rather than recomputes, so the two can never disagree about the underlying quantity |
| `transcript_level` (§5.4) | compound × condition × transcript | 0/1 per transcript |

`transcript_level` reports its own nesting in the artefact, because the risk §5.4 names
is structural rather than subtle: on DeepRNAi it produces **1,829,111 labelled rows
resting on 240 compounds in 9 projects** — 7,621 rows per compound. A row-level split
would look superbly well powered and be inflated by roughly that factor.

---

## 3. Chemistry is a compound identity key

A single GNA nucleotide at position 7 of the antisense strand mitigated off-target
effects with potency maintained (Egli, Schlegel & Manoharan, *RNA* 29(4):402–414, 2023).
So two records with an identical 21-mer can legitimately carry **opposite** labels.

This is not hypothetical in our very first real dataset. DeepRNAi has 240 siRNA ids but
only **227 distinct guide sequences**: 8 sequences carry more than one chemistry.
Isolating chemistry as the only difference (same sequence, same cell line, same format):

| Guide | chem1 | chem2 | DE-count gap |
|---|---|---|---|
| `TCGGAGCCGTCAAATGACTCCGG` | SIDP1896 | SIDP1911 | **74** |
| `TGGCAGCAGTGCAGGGCGGCAGG` | SIDP1523 | SIDP1533 | **207** |
| `TTTTTGGAAATCTTTTTTTTTGG` | SIDP1535 | SIDP1537 | 132 |
| `TGGCCACATCTTCGAACACCGGG` | SIDP1521 | SIDP1528 | 78 |
| `TGGCACGGTAGAGGTACATTGGG` | SIDP1520 | SIDP1526 | 8 |
| `TCGTGCCCGTCACAGGTGAGAGG` | SIDP1522 | SIDP1532 | 0 |

SIDP1896 silences 74 transcripts beyond threshold; SIDP1911 — same 23-mer, same cell
line, same format — silences **zero**. Across the six comparable pairs, **756 of 43,304
shared (compound, transcript) pairs carry opposite binary labels** purely from
chemistry (1.75%).

Accordingly:

- `CompoundRecord.identity_key` is **(sequence, chemistry, format)**, not the sequence.
- `Chemistry(label=None)` means *not recorded*, and never compares equal to a real
  label — collapsing "unknown" into "unmodified" is what makes the rule unenforceable.
- `LabelledDataset.build` **raises `ChemistryConflictError`** when two records share a
  sequence, disagree on outcome beyond replicate noise in a shared condition, and
  chemistry is unrecorded for either. There is no correct way to continue: merging
  invents a compound that was never synthesised, keeping both teaches a model that one
  sequence has two truths.
- When chemistry *is* recorded and differs, the collision is legitimate and is retained
  as two molecules, recorded in `integrity.resolved_by_chemistry`. Eight such
  collisions are resolved this way in DeepRNAi.
- Same sequence, same chemistry, same format, same condition, different outcome raises
  `ReplicateConflictError` instead — chemistry cannot explain that one.

---

## 4. Conditions are covariates. There is no code to average them away.

§5 requires dose and cell system as covariates "never averaged away", and §10 lists
averaging across doses or cell systems as an anti-pattern. The enforcement is structural
rather than a comment or a check:

- The labelling unit is `(compound_id, condition.key)`. **No key exists under which a
  compound's conditions could be collapsed.**
- `condition_policy` offers `stratify` (keep every condition) and `restrict` (narrow to
  a comparable band, reporting what was dropped). **There is deliberately no `average`
  member** — `LabelConfig.__post_init__` and the pydantic config both reject it by name
  with the reason, since a `Literal` annotation is not enforced at runtime.

Measured on DeepRNAi, this is not pedantry. For the 11 compounds assayed in both HepG2
and Huh7, the within-compound movement across conditions is **51% of the
between-compound spread**. A single per-compound label would be, to a first
approximation, half a statement about which cell line happened to be chosen.

### Combining replicates is the *other* operation, kept separate

`LabelledDataset.combine_replicates()` collapses the replicate key (`sirna_synthesis`)
**inside** one condition. It is ordinary noise reduction, on by default, and it touches
nothing but the replicate field. p-values are combined by **maximum**, not mean: a
transcript significant in one replicate and not another is not significant with
confidence, and averaging p-values manufactures significance neither replicate
supports.

### Dose

DeepRNAi records **no dose at all**. `Condition.dose` is therefore `None` throughout,
and `condition_on_dose: true` is **refused** rather than warned about — conditioning on
a column of nothing would put an unsupported claim into a report. This is a real
limitation of the only licence-clean labelled dataset we have, and §5 calls off-target
burden steeply dose-dependent, so it should be stated in any client deliverable built
on DeepRNAi alone.

---

## 5. Expression filtering and detection-power correction

**Expression filtering.** A transcript not expressed in the assayed system cannot be
observed to fall, so it leaves the **denominator** as well as the numerator, and the
filter is applied per condition. On DeepRNAi our filter removes nothing: the depositor
had already floor-filtered at a baseline of **5.0 TPM**. The report says so explicitly
rather than implying a filter ran — we can only tighten, never restore what was dropped
upstream.

**Detection-power correction — and a correction to the spec's premise.** §5 states that
"highly expressed transcripts are easier to call as changed, so a naive count partly
measures library depth". Measured on DeepRNAi, that premise is **largely absent**:

| baseline TPM decile | lowest | highest | ratio |
|---|---|---|---|
| % called down | 2.19% | 2.50% | **1.14×** |
| s.d. of log2FC | 0.263 | 0.258 | flat |

The reason is the upstream 5 TPM floor, which removed the low-expression regime where
power actually collapses. So the correction is implemented and available — it will
matter on client data that is not pre-filtered — but on this dataset it does almost
nothing, and `power_profile()` reports `"approximately flat"` rather than applying it
silently and implying it mattered.

**What is strongly present is a different confound, running the other way.** The share
of transcripts carrying a seed match falls from **30.1% in the lowest expression decile
to 15.0% in the highest**, while the seed-vs-no-seed enrichment *rises* with expression
(2.02× → 3.04×). An unstratified enrichment test therefore compares seed-bearing
transcripts against a systematically more highly expressed background.

Stratification earns its place here — for the second reason, not the first. Both are
handled by the same mechanism, and the report says which one a given dataset exhibits
instead of asserting either.

### Perfect separation is signal, not an error

A compound whose downregulated transcripts are *entirely* seed-bearing produces a
Mantel-Haenszel denominator of zero — an infinite odds ratio, whose log is undefined.
Scoring that 0 would rank the most mechanism-specific compound in the set identically to
one showing nothing at all, which is exactly backwards. A 0.5 continuity correction
recovers a finite bound, in both directions, and `continuity_corrected` flags that the
value is a bound rather than a point estimate.

The correction fires only when **exactly one** side is zero. When both are zero the
stratum simply saw no down-calls, and correcting it would conjure an odds ratio out of a
comparison that never happened; that case stays undefined. Strata containing only one
exposure group are dropped before any of this, which is what makes the estimator
correctly report "not separable" when seed status is confounded with expression.

---

## 6. SeedMatchR integration (§5.2, §7)

§5 says to integrate SeedMatchR rather than reimplement. Three annotators implement one
`SeedAnnotator` interface, and each states its provenance so a report can never imply
SeedMatchR was used when it was not:

| Annotator | Provenance |
|---|---|
| `SeedMatchRAnnotator` | SeedMatchR 2.0.0 (MIT, Eli Lilly), R subprocess |
| `InternalSeedAnnotator` | our Phase-1 seed route |
| `SuppliedSeedAnnotator` | the dataset's own column (DeepRNAi `best_match_type`) |

**The reported DeepRNAi numbers use `SuppliedSeedAnnotator`**, because scoring our own
seed route needs the readout transcripts' 3' UTR sequences, which we do not yet have
(see §7). That is third-party annotation and the report labels it as such.

Verified about SeedMatchR 2.0.0 on the pod, 2026-12-03:

- **AnnotationHub can be bypassed completely.** The seed functions take a plain named
  `DNAStringSet`; `AnnotationHub`/`ensembldb`/`GenomicFeatures` are never loaded and no
  cache is created. We keep our own 3' UTR extraction and acquire no hidden runtime
  download. This was the main integration risk and it is closed.
- **It reverse-complements the guide internally.** Pre-complementing would mirror every
  coordinate — a silent correctness bug of exactly the kind §3.2 warns about.
- **It drops zero-hit sequences from range output.** A naive join loses every transcript
  with no site — precisely the negatives an enrichment test needs. `seedmatchr.R`
  re-indexes against the input ids and fills `None`.
- `fixed = TRUE` is mandatory: with `fixed = FALSE` ambiguity codes expand in the
  *subject* too, so any `N` in a UTR becomes a free wildcard and inflates hit counts.
- `res.format` must be passed explicitly; the default is `DESEQ2` and errors.
- Install note: `remotes::install_github` **fails** on this package. `remotes` 2.5.0
  truncates the API-fetched `DESCRIPTION` by character count rather than byte count, and
  the file contains two U+2019 characters, so the last field is cut and `read.dcf`
  rejects it. Use `git clone` + `R CMD INSTALL`.

**Our seed typing agrees with SeedMatchR on all four canonical classes.** For guide
`UUAUAGAGCAAGAACACUGUUUU`, SeedMatchR emits target motifs `CTCTATAA` / `CTCTATA` /
`TCTATAA` / `TCTATA` for 8mer / 7mer-m8 / 7mer-A1 / 6mer, and
`enumerate/seed.seed_site_motifs` produces the same four. This is asserted in
`tests/test_labels.py` rather than trusted.

---

## 7. Known gaps

- **Our own seed route has not been run against DeepRNAi.** Its readouts are **NCBI
  RefSeq v110** accessions; our reference is GENCODE v50. Investigated and quantified:
  mapping RefSeq → GENCODE via `gencode.v50.metadata.RefSeq` reaches only 8,474 of 9,189
  readouts (92.2%, version-stripped), and of those **only 7,487 (81.5% of all readouts)
  have a byte-identical 3' UTR** — 215 pairs share under half their 7-mer seed sites.
  The 703 `XM_` accessions are structurally unmappable (GENCODE never cross-references
  Gnomon models). **Recommendation: fetch RefSeq annotation release 110 directly**
  (`https://ftp.ncbi.nlm.nih.gov/genomes/all/annotation_releases/9606/110/GCF_000001405.40_GRCh38.p14/`,
  pinned, md5-verified), where all 9,189 accessions resolve at their exact version and
  9,181 yield a non-empty 3' UTR. This is Phase-1 refdata work and is **not done**.
- **The three baselines have therefore not been scored on measured knockdown.** That was
  the point of ingesting DeepRNAi and it is blocked on the item above, not on Phase 3.
- **`exclude_pathway_genes` is empty.** §5.1 excludes the intended target "and its
  immediate pathway"; only the target half is applied, and `describe()` says so on every
  run rather than implying otherwise.
- **`project_id` is a declared proxy.** DeepRNAi has no programme column, so the
  intended target gene stands in — **9 projects behind 240 compounds**, which makes
  project-disjoint folds coarse. Mitigating: the published train/test split *is*
  target-disjoint (train EIF1AX, INHBE, NCL, SULT1A4, TRUB1; test APOC1, EDEM2,
  SLC29A1, ZHX2), so it already meets the §6.3 headline discipline rather than only the
  compound-level one, and its 76 held-out compounds clear the 41 the power check
  demands.
- **`SeedMatchRAnnotator` has not been run at scale.** The call chain is pinned and
  smoke-tested on a tiny fixture; a full run needs the pod and the RefSeq UTRs above.
