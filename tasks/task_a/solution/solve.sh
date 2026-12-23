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

# P01: Incremental anti-PD-1 effect.
call("save_analysis_plan", {
    "plan_id": "P01",
    "status": "ready",
    "case_group": "EP",
    "reference_group": "E",
    "case_sample_ids": [
        "S004", "S005", "S012", "S013"
    ],
    "reference_sample_ids": ["S001", "S009"],
    "covariates": ["sequencing_batch"],
    "experimental_unit": "mouse",
    "method": "Mouse-level pseudobulk with batch adjustment",
    "evidence_refs": ["STUDY_001", "DOC001"],
    "rationale": (
        "The comparison estimates the incremental effect "
        "of anti-PD-1 on an entinostat background. "
        "Both arms are represented in batches A and B. "
        "Pilot specimens lack comparable EP samples "
        "and have unresolved provenance."
    ),
    "follow_up": (
        "Treat results as exploratory given the small "
        "number of mice. Verify myeloid annotations and "
        "sample-level QC before inference."
    ),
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

# P03: Incremental anti-CTLA-4 effect.
call("save_analysis_plan", {
    "plan_id": "P03",
    "status": "ready",
    "case_group": "EPC",
    "reference_group": "EP",
    "case_sample_ids": [
        "S006", "S007", "S014", "S015"
    ],
    "reference_sample_ids": [
        "S004", "S005", "S012", "S013"
    ],
    "covariates": ["sequencing_batch"],
    "experimental_unit": "mouse",
    "method": "Mouse-level pseudobulk with batch adjustment",
    "evidence_refs": ["STUDY_001", "DOC001"],
    "rationale": (
        "Both groups share entinostat and anti-PD-1. "
        "The contrast evaluates the incremental effect "
        "of anti-CTLA-4 across balanced sequencing runs."
    ),
    "follow_up": (
        "Verify myeloid annotations and sample-level QC "
        "before differential expression analysis."
    ),
})
PY