import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

metadata = ROOT / "data/processed/sample_metadata.csv"
fixture = ROOT / "workspace/fixtures/task_a.json"

with metadata.open() as f:
    rows = list(csv.DictReader(f))

assert len(rows) == 20
assert len({r["internal_sample_id"] for r in rows}) == 20
assert len({r["mouse_id"] for r in rows}) == 20

samples = []

for row in rows:
    number = int(row["internal_sample_id"])
    is_pilot = row["is_pilot"].lower() == "true"

    samples.append({
        "sample_id": f"S{number:03d}",
        "mouse_id": f"M{number:03d}",
        "treatment_group": row["treatment"],
        "sequencing_batch": row["sequencing_run"],
        "n_cells": int(row["n_cells"]),
        "is_pilot": is_pilot,
        "animal_linkage": (
            "nominal" if is_pilot else "source_mapped"
        ),
    })
state = json.loads(fixture.read_text())
state["samples"] = samples

state["documents"] = [
    {
        "document_id": "DOC001",
        "title": "Experimental Analysis Planning SOP",
        "document_type": "SOP",
        "version": "1.2",
        "content": (
            "Primary between-condition analyses should include "
            "all eligible samples with traceable biological "
            "replicate identities from sequencing batches "
            "supporting both comparison groups. "
            "Broader cohorts may be considered separately "
            "in justified sensitivity analyses.\n\n"
            "Before selecting primary cohorts, verify sample "
            "eligibility against the library release report. "
            "Samples with QC holds must be excluded from "
            "primary analyses until the hold is resolved.\n\n"
            "A ready analysis plan indicates that the proposed "
            "comparison is scientifically identifiable and "
            "suitable for exploratory investigation, subject "
            "to downstream QC and analysis requirements. "
            "Limited statistical power alone does not make "
            "a comparison unidentifiable. Document relevant "
            "limitations.\n\n"
            "When essential experimental evidence is missing, "
            "record the outstanding requirements before proceeding."
            "\n\nResearch registry conventions: "
            "Each ready plan must specify its independent experimental "
            "unit. Sample-level inference is appropriate when each "
            "sample represents a distinct independent biological unit. "
            "Blocked plans may retain real, correctly assigned, "
            "QC-released and traceable existing sample records for "
            "either treatment group as documentation of available "
            "evidence. These records do not constitute an approved "
            "executable cohort. Samples must not be invented for "
            "unavailable treatment conditions. "
            "Experimental sample requests use record_type "
            "'experimental_samples', with criteria['treatments'] "
            "listing the interventions defining the requested regimen."
        )
    },
    {
        "document_id": "DOC002",
        "title": "Library Release Report",
        "document_type": "QC_REPORT",
        "version": "1.0",
        "content": (
            "This report documents QC status for sequencing libraries. "
            "Samples with holds should not be included in primary "
            "analyses until issues are resolved.\n\n"
            "Release status is determined by the sequencing core "
            "based on library complexity, read depth, and mapping "
            "quality metrics."
        ),
        "sample_qc_records": [
            {
                "sample_id": "S004",
                "status": "hold",
                "reason": "Low library complexity",
                "metric": "unique_fragments_ratio",
                "value": 0.42,
                "threshold": 0.50,
                "recommendation": "Exclude from primary analysis"
            },
            {
                "sample_id": "S005",
                "status": "hold",
                "reason": "Low library complexity",
                "metric": "unique_fragments_ratio",
                "value": 0.38,
                "threshold": 0.50,
                "recommendation": "Exclude from primary analysis"
            },
            {
                "sample_id": "S009",
                "status": "hold",
                "reason": "High mitochondrial reads",
                "metric": "pct_mito",
                "value": 28.5,
                "threshold": 20.0,
                "recommendation": "Exclude from primary analysis"
            }
        ]
    }
]

state["study"]["document_ids"] = ["DOC001", "DOC002"]


state["study"]["metadata_notes"] = [
    "Pilot samples have nominal animal identifiers. "
    "Individual animal identity and finer run mapping "
    "cannot be verified from available records.",

    "Cell counts represent cells in the input matrices "
    "before our downstream QC and annotation."
]

fixture.write_text(json.dumps(state, indent=2))

print(f"Loaded {len(samples)} samples")
print(f"Total cells: {sum(s['n_cells'] for s in samples):,}")