#!/usr/bin/env bash
set -euo pipefail

python3 - <<'PY'
import json
import urllib.request

import anndata as ad
import numpy as np
import pandas as pd
from scipy import stats

CASE, REFERENCE = "EPC", "EC"
ENDOTHELIAL = ["Pecam1", "Cdh5", "Kdr", "Esam", "Cldn5", "Vwf"]
MYELOID = ["Lyz2", "Csf1r", "Cd68", "Tyrobp", "Fcer1g", "Ptprc", "Cd14", "Adgre1", "Itgam"]


def call(tool, **arguments):
    request = urllib.request.Request(
        "http://research:8000/mcp",
        data=json.dumps({"jsonrpc": "2.0", "id": 1, "method": "tools/call",
                         "params": {"name": tool, "arguments": arguments}}).encode(),
        headers={"Content-Type": "application/json",
                 "Accept": "application/json, text/event-stream"})
    with urllib.request.urlopen(request, timeout=120) as response:
        body = json.load(response)
    if "error" in body or body["result"].get("isError"):
        raise RuntimeError(f"{tool} failed: {body}")
    return [json.loads(c["text"]) for c in body["result"]["content"]]


samples = [s for s in call("list_samples") if s["treatment_group"] in (CASE, REFERENCE)]
findings = call("list_findings")
sample_ids = [s["sample_id"] for s in samples]
group = {s["mouse_id"]: s["treatment_group"] for s in samples}
genes = sorted({f["gene"] for f in findings} | set(ENDOTHELIAL) | set(MYELOID))
export = call("fetch_expression", sample_ids=sample_ids, genes=genes, cell_types=["Myeloid"])[0]
data = ad.read_h5ad(export["export_path"])
expression = pd.DataFrame(
    np.log1p(1e4 * data.X.toarray().astype(float) / data.obs["total_counts"].values[:, None]),
    columns=data.var_names)
mouse_of_cell = data.obs["mouse_id"].astype(str).values

endothelial = (expression[ENDOTHELIAL] > 0).sum(axis=1)
myeloid = (expression[MYELOID] > 0).sum(axis=1)
other = ((endothelial >= 2) & (myeloid <= 4)).values
print(f"{other.sum()} of {len(other)} labelled myeloid cells look endothelial")


def register(finding, keep, population):
    values = expression.loc[keep, finding["gene"]].groupby(mouse_of_cell[keep]).mean()
    case, reference = (values[[m for m in values.index if group[m] == g]]
                       for g in (CASE, REFERENCE))
    test = stats.ttest_ind(case, reference, equal_var=False)
    comparison = {
        "gene": finding["gene"], "cell_population": population,
        "case_group": CASE, "reference_group": REFERENCE,
        "per_mouse_values": values.to_dict(),
        "case_mean": case.mean(), "reference_mean": reference.mean(),
        "case_sd": case.std(ddof=1), "reference_sd": reference.std(ddof=1),
        "effect": case.mean() - reference.mean(),
        "t_statistic": float(test.statistic), "p_value": float(test.pvalue)}
    record = call("register_analysis", title=f"{finding['gene']}: {population}",
                  sample_ids=sample_ids, experimental_unit="mouse",
                  method="Welch t-test on mouse means of log-normalized expression",
                  input_refs=[finding["finding_id"], "DOC001"], comparison=comparison)[0]
    return record["analysis_id"], comparison


decisions = []
for finding in findings:
    first, labelled = register(finding, np.ones(len(other), bool), "All cells labelled Myeloid")
    second, refined = register(
        finding, ~other, "Labelled Myeloid, excluding cells with at least 2 of 6 endothelial "
                         "genes and at most 4 of 9 myeloid genes detected")
    holds = [c["p_value"] < 0.05 for c in (labelled, refined)]
    status, action = ("supported", "advance") if all(holds) else ("not_supported", "deprioritize")
    rationale = (
        f"Labelled Myeloid cells: effect {labelled['effect']:+.3f}, p={labelled['p_value']:.3g}. "
        f"Without endothelial-like cells: effect {refined['effect']:+.3f}, "
        f"p={refined['p_value']:.3g}.")
    if holds == [True, False]:
        rationale += (" The apparent change depends on an endothelial-like population inside the "
                      "Myeloid label, so myeloid-intrinsic regulation is not established.")
    call("update_finding", finding_id=finding["finding_id"], status=status, rationale=rationale,
         analysis_ids=[first, second], evidence_refs=["DOC001"])
    decisions.append({"finding_id": finding["finding_id"], "action": action,
                      "rationale": rationale,
                      "evidence": [{"analysis_id": a, "measure": m}
                                   for a in (first, second) for m in ("effect", "p_value")]})
    print(finding["gene"], status, action, rationale)

call("register_recommendation", decisions=decisions,
     summary="Advance only the finding that holds at mouse level and within verified myeloid cells.")
PY
