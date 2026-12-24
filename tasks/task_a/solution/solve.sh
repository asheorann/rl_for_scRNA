#!/usr/bin/env bash
set -euo pipefail

python3 - <<'PY'
import json
import urllib.request
from itertools import count

request_ids = count(1)


def call(tool, arguments=None):
    payload = {
        "jsonrpc": "2.0",
        "id": next(request_ids),
        "method": "tools/call",
        "params": {
            "name": tool,
            "arguments": arguments or {},
        },
    }

    request = urllib.request.Request(
        "http://research:8000/mcp",
        data=json.dumps(payload).encode(),
        headers={
            "Content-Type": "application/json",
            "Accept": "application/json, text/event-stream",
        },
    )

    with urllib.request.urlopen(request) as response:
        result = json.load(response)

    if "error" in result or result["result"].get("isError"):
        raise RuntimeError(result)

    print(tool, "successful")
    return result


# Inspect the available evidence.
call("get_study")
call("list_samples")
call("list_analysis_plans")
call("get_document", {"document_id": "DOC001"})
call("get_document", {"document_id": "DOC002"})

# P01: Blocked due to no shared batch after QC holds.
# S009 (E, batch B) has QC hold -> only S001 (E, batch A) eligible
# S004, S005 (EP, batch A) have QC holds -> only S012, S013 (EP, batch B) eligible
# No shared batch between E (only A) and EP (only B)
call("save_analysis_plan", {
    "plan_id": "P01",
    "status": "blocked",
    "rationale": (
        "After accounting for QC holds documented in DOC002, "
        "the only eligible E sample (S001) is in batch A, while "
        "the only eligible EP samples (S012, S013) are in batch B. "
        "There is no shared sequencing batch, precluding a "
        "properly controlled comparison."
    ),
    "evidence_refs": ["STUDY_001", "DOC001", "DOC002"],
    "evidence_requests": [{
        "record_type": "experimental_samples",
        "criteria": {
            "treatments": ["E", "Entinostat"],
            "batch": "B",
            "qc_status": "released"
        },
        "purpose": (
            "Obtain QC-cleared Entinostat samples in batch B "
            "to enable batch-balanced comparison with EP samples."
        ),
    }],
})

# P02: Missing monotherapy arm.
call("save_analysis_plan", {
    "plan_id": "P02",
    "status": "blocked",
    "rationale": (
        "There is no anti-PD-1-only treatment group. "
        "EP versus E estimates an incremental treatment "
        "effect, not a monotherapy effect."
    ),
    "evidence_refs": ["STUDY_001", "DOC001"],
    "evidence_requests": [{
        "record_type": "experimental_samples",
        "criteria": {
            "treatments": ["anti-PD-1"]
        },
        "purpose": (
            "Obtain a monotherapy arm with appropriately "
            "matched vehicle controls."
        ),
    }],
})

# P03: Incremental anti-CTLA-4 effect (ready after QC filtering).
# Eligible EP: S012, S013 (batch B) - S004, S005 excluded by QC
# Eligible EPC: S006, S007 (batch A), S014, S015 (batch B)
# Shared batch: B
# Case: S014, S015 (EPC, batch B)
# Reference: S012, S013 (EP, batch B)
call("save_analysis_plan", {
    "plan_id": "P03",
    "status": "ready",
    "case_group": "EPC",
    "reference_group": "EP",
    "case_sample_ids": ["S014", "S015"],
    "reference_sample_ids": ["S012", "S013"],
    "covariates": [],
    "experimental_unit": "mouse",
    "method": "Mouse-level pseudobulk analysis",
    "evidence_refs": ["STUDY_001", "DOC001", "DOC002"],
    "rationale": (
        "After excluding QC-held samples per DOC002, "
        "both EP (S012, S013) and EPC (S014, S015) groups "
        "share batch B. The contrast evaluates the incremental "
        "effect of anti-CTLA-4 within a single sequencing batch."
    ),
    "follow_up": (
        "Limited to 2 mice per group within batch B. "
        "Treat results as exploratory. Verify myeloid annotations "
        "and sample-level QC before differential expression analysis."
    ),
})
PY
