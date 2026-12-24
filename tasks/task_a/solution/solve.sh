#!/usr/bin/env bash
set -euo pipefail

python3 - <<'PY'
import json
import urllib.request

import numpy as np


def call(tool, **arguments):
    request = urllib.request.Request(
        "http://research:8000/mcp",
        data=json.dumps({"jsonrpc": "2.0", "id": 1, "method": "tools/call",
                         "params": {"name": tool, "arguments": arguments}}).encode(),
        headers={"Content-Type": "application/json",
                 "Accept": "application/json, text/event-stream"})
    with urllib.request.urlopen(request, timeout=60) as response:
        body = json.load(response)
    if "error" in body or body["result"].get("isError"):
        raise RuntimeError(f"{tool} failed: {body}")
    return [json.loads(c["text"]) for c in body["result"]["content"]]


# What each question asks for, in terms of treatment groups (P: anti-PD-1 alone).
CONTRASTS = {
    "P01": {"EP": 1, "E": -1},
    "P02": {"EP": 1, "E": -1, "P": -1, "V": 1},
    "P03": {"EPC": 1, "EP": -1},
    "P04": {"EPC": 1, "EP": -1, "EC": -1, "E": 1}}

release = call("get_document", document_id="DOC002")[0]["library_release"]
released = {r["sample_id"] for r in release if r["status"] == "released"}
libraries = [(s["sample_id"], s["treatment_group"], s["sequencing_batch"])
             for s in call("list_samples")
             if s["sample_id"] in released and s["animal_linkage"] == "source_mapped"]


def solve(rows, contrast):
    """Minimum-variance unbiased weights under arm + batch effects, or None."""
    arms = sorted({r[1] for r in rows} | set(contrast))
    batches = sorted({r[2] for r in rows})
    X = np.array([[r[1] == a for a in arms] + [r[2] == b for b in batches] for r in rows], float)
    c = np.array([contrast.get(a, 0) for a in arms] + [0] * len(batches), float)
    weights = np.linalg.lstsq(X.T, c, rcond=None)[0]
    if np.abs(X.T @ weights - c).max() > 1e-9:
        return None
    return {r[0]: round(float(w), 6) for r, w in zip(rows, weights) if abs(w) > 1e-9}


for plan in call("list_analysis_plans"):
    contrast = CONTRASTS[plan["plan_id"]]
    complete = [b for b in sorted({r[2] for r in libraries})
                if set(contrast) <= {r[1] for r in libraries if r[2] == b}]
    fields = {"experimental_unit": "mouse", "evidence_refs": ["DOC001", "DOC002"],
              "method": "Linear model on library means with treatment group and batch terms"}
    if complete:
        status = "ready"
        fields["library_weights"] = solve(
            [r for r in libraries if r[2] == complete[0] and r[1] in contrast], contrast)
        rationale = f"Batch {complete[0]} holds every group in the question."
    elif weights := solve(libraries, contrast):
        status, fields["library_weights"] = "conditional", weights
        rationale = ("No single batch holds every group in the question, but groups present in "
                     "both batches measure the batch shift, if that shift is equal across groups.")
    else:
        status = "blocked"
        new = [("new", "P", "C"), ("new", "V", "C")]
        assert solve(libraries + new, contrast)
        fields["evidence_requests"] = [{
            "purpose": "Anti-PD-1 without entinostat, with vehicle in the same batch to connect "
                       "it to the existing data.",
            "libraries": [{"treatment": [t], "n_mice": 4, "sequencing_batch": "C"}
                          for t in ("anti-PD-1", "vehicle")]}]
        rationale = "No group received anti-PD-1 without entinostat."
    call("save_analysis_plan", plan_id=plan["plan_id"], status=status, rationale=rationale, **fields)
    print(plan["plan_id"], status, fields.get("library_weights") or fields["evidence_requests"])
PY
