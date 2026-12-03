"""Adapter for the DeepRNAi public dataset (CC BY 4.0).

The first real measured-knockdown data this pipeline has seen. Everything before Phase 3
was validated against published *predictions* or synthetic sets.

Licence: the **dataset** is CC BY 4.0 and may be used commercially with attribution.
The *manuscript* is CC-BY-NC-ND and the model weights are proprietary -- neither is used
here. See `third_party/LICENCES.md`.

Citation (required by CC BY): Masse NY, Lau TTY, Wintersinger J, Slobodyanyuk M, Li R,
Chu VS, Zhu H, Kanuparthi B, La J, Fischbacher B, Arseneault K, Johnson S, Lu W-T,
Lorincz-Comi N, Bohn E, Cole CB, Hoffman GR, Lazar NH, Findlay SD, Celaj A, Frey BJ.
*DeepRNAi: Predicting on- and off-target siRNA activity and establishing a benchmark.*
bioRxiv 2026; doi:10.64898/2026.11.12.766311.

What this adapter has to decide, and says out loud
--------------------------------------------------
* **Project id is a declared proxy.** The dataset has no programme column. The nearest
  honest analogue is the intended target gene -- compounds against one target share
  sequence space the way a programme's compounds do -- but there are only **9** of them
  for 240 siRNAs, so project-disjoint folds are coarse. `project_from` makes the choice
  explicit and `PROJECT_PROXY_NOTE` travels into the report.

* **Dose is absent.** There is no dose column. `Condition.dose` is therefore `None`
  everywhere, which `LabelConfig.condition_on_dose=True` refuses to accept rather than
  conditioning on a column of nothing.

* **`sirna_synthesis` is the replicate key**, not a condition: the same molecule
  synthesised again. `cell_line` is the condition. Keeping these apart is exactly the
  distinction §5 insists on.

* **Chemistry is recorded**, as `chemistry1`/`chemistry2`. This matters more than it
  looks: 8 guide sequences in this dataset carry more than one chemistry, and they do
  not agree. SIDP1896 and SIDP1911 share the 23-mer `TCGGAGCCGTCAAATGACTCCGG` in the
  same cell line and format, and differ only in chemistry -- one silences 74 transcripts
  beyond threshold, the other silences **0**. Keying compound identity on sequence
  alone would merge them.
"""

from __future__ import annotations

import csv
import gzip
from collections.abc import Iterable, Mapping, Sequence
from pathlib import Path
from typing import Any, Literal

from sirna_ot.labels.dataset import LabelledDataset
from sirna_ot.labels.records import (
    Chemistry,
    CompoundRecord,
    Condition,
    LabelError,
    Measurement,
)

SOURCE = "DeepRNAi public dataset (deepgenomics/DeepRNAi)"
LICENCE = "CC BY 4.0"
CITATION = (
    "Masse NY et al. DeepRNAi: Predicting on- and off-target siRNA activity and "
    "establishing a benchmark. bioRxiv 2026. doi:10.64898/2026.11.12.766311"
)

PROJECT_PROXY_NOTE = (
    "project_id is a declared PROXY, not a programme id: the dataset has no programme "
    "column, so the intended target gene stands in for it. There are only 9 target "
    "genes behind 240 siRNAs, so project-disjoint folds are coarse. The published "
    "train/test split is itself target-disjoint (train: EIF1AX, INHBE, NCL, SULT1A4, "
    "TRUB1; test: APOC1, EDEM2, SLC29A1, ZHX2), so it already meets the §6.3 headline "
    "discipline rather than only the compound-level one."
)

#: Columns the adapter requires. A missing one is a hard failure: silently defaulting
#: any of them would change the labels without changing anything visible.
REQUIRED_COLUMNS = (
    "sirna_id",
    "sirna_guide_seq",
    "sirna_synthesis",
    "readout_transcript_id",
    "readout_gene_name",
    "target_gene_name",
    "target_transcript_id",
    "cell_line",
    "chemistry",
    "format",
    "split",
    "baseline_tpm",
    "log2fc_centered",
    "padj_diffexp",
    "best_match_type",
)

#: DeepRNAi's own site vocabulary -> ours. `NPM (15mer)` is a near-perfect match, which
#: is the near-match route's business (§3.3), not a seed site, so it maps to None here
#: rather than being quietly counted as a seed match.
SUPPLIED_SITE_CLASSES: dict[str, str | None] = {
    "UTR3 8mer seed": "8mer",
    "UTR3 7mer_m8 seed": "7mer-m8",
    "UTR3 7mer_A1 seed": "7mer-A1",
    "UTR3 6mer seed": "6mer",
    "NPM (15mer)": None,
    "On target": None,
    "Other": None,
}


def _open(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", newline="")
    return open(path, "r", encoding="utf-8", newline="")


def load(
    path: str | Path,
    *,
    split: Literal["train", "test", "all"] = "all",
    project_from: Literal["target_gene_name", "none"] = "target_gene_name",
    compound_ids: Sequence[str] | None = None,
    max_rows: int | None = None,
) -> tuple[LabelledDataset, dict[str, Mapping[str, str | None]]]:
    """Load DeepRNAi into our own types.

    Returns the dataset and the **supplied** seed-annotation table, keyed by guide
    sequence then transcript id, for `SuppliedSeedAnnotator`. The annotation is handed
    back separately rather than folded into `Measurement` so that using someone else's
    annotation is always a deliberate act with its own provenance.
    """
    path = Path(path)
    if not path.exists():
        raise LabelError(
            f"DeepRNAi dataset not found at {path}. It is CC BY 4.0 and downloadable "
            "from https://github.com/deepgenomics/DeepRNAi "
            "(data/deeprnai_dataset.csv.gz)."
        )

    wanted = set(compound_ids) if compound_ids else None
    records: dict[str, CompoundRecord] = {}
    measurements: list[Measurement] = []
    supplied: dict[str, dict[str, str | None]] = {}
    conditions: dict[str, Condition] = {}
    unknown_match_types: set[str] = set()

    with _open(path) as handle:
        reader = csv.DictReader(handle)
        missing = [c for c in REQUIRED_COLUMNS if c not in (reader.fieldnames or [])]
        if missing:
            raise LabelError(
                f"DeepRNAi file {path} is missing required column(s): {missing}. "
                f"Found: {reader.fieldnames}"
            )

        for row in reader:
            if split != "all" and row["split"] != split:
                continue
            compound_id = row["sirna_id"]
            if wanted is not None and compound_id not in wanted:
                continue

            guide = row["sirna_guide_seq"].strip().upper()
            if compound_id not in records:
                records[compound_id] = CompoundRecord(
                    compound_id=compound_id,
                    guide=guide,
                    chemistry=Chemistry(
                        label=row["chemistry"].strip() or None, scheme="deeprnai"
                    ),
                    format=row["format"].strip() or None,
                    synthesis=row["sirna_synthesis"].strip() or None,
                    project_id=(
                        row["target_gene_name"].strip()
                        if project_from == "target_gene_name"
                        else None
                    ),
                    target_gene=row["target_gene_name"].strip() or None,
                    target_transcript_id=row["target_transcript_id"].strip() or None,
                )

            cell = row["cell_line"].strip()
            if cell not in conditions:
                # dose is genuinely absent from this dataset -- see the module docstring.
                conditions[cell] = Condition(cell_system=cell, dose=None)

            transcript_id = row["readout_transcript_id"].strip()
            match_type = row["best_match_type"].strip()
            if match_type not in SUPPLIED_SITE_CLASSES:
                unknown_match_types.add(match_type)
            supplied.setdefault(guide, {})[transcript_id] = SUPPLIED_SITE_CLASSES.get(
                match_type
            )

            measurements.append(
                Measurement(
                    compound_id=compound_id,
                    condition=conditions[cell],
                    transcript_id=transcript_id,
                    gene_name=row["readout_gene_name"].strip() or None,
                    log2fc=float(row["log2fc_centered"]),
                    padj=float(row["padj_diffexp"]),
                    baseline_expression=float(row["baseline_tpm"]),
                    replicate=row["sirna_synthesis"].strip() or None,
                    is_on_target=transcript_id == row["target_transcript_id"].strip(),
                )
            )
            if max_rows is not None and len(measurements) >= max_rows:
                break

    if unknown_match_types:
        raise LabelError(
            f"unrecognised best_match_type value(s): {sorted(unknown_match_types)}. "
            "Mapping an unknown site class to 'no seed match' would quietly shrink the "
            "seed-bearing set; add them to SUPPLIED_SITE_CLASSES deliberately."
        )

    notes = [f"citation (CC BY 4.0 attribution): {CITATION}"]
    if project_from == "target_gene_name":
        notes.append(PROJECT_PROXY_NOTE)
    else:
        notes.append(
            "project_id is unset: project-disjoint splits are unavailable and only "
            "compound-level splits can be reported"
        )
    notes.append(
        "dose is not recorded anywhere in this dataset; cell line is the only "
        "condition covariate available, and sirna_synthesis is the replicate key"
    )

    dataset = LabelledDataset.build(
        sorted(records.values(), key=lambda r: r.compound_id),
        measurements,
        source=SOURCE,
        licence=LICENCE,
        notes=notes,
    )
    return dataset, supplied
