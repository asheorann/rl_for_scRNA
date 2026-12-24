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
# The population each gene's finding is about.
GENES = {"Cybb": "Myeloid", "Apoe": "Myeloid", "Il1b": "Cancer"}
LINEAGE = {
    "Cancer": ["Epcam", "Krt8", "Krt18", "Krt19", "Cldn4", "Cldn7"],
    "Myeloid": ["Tyrobp", "Fcer1g", "Lyz2", "C1qa", "Csf1r", "Cd68",
                "S100a8", "S100a9", "Csf3r", "Cxcr2"],
    "CAF": ["Col1a1", "Col1a2", "Col3a1", "Dcn", "Rgs5"],
    "Endothelial": ["Pecam1", "Cdh5", "Kdr"],
    "Lymphoid": ["Cd3e", "Cd3d", "Cd79a", "Nkg7"],
}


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


def difference(values, group):
    case, reference = (values[group[values.index] == g] for g in (CASE, REFERENCE))
    interval = stats.ttest_ind(case, reference, equal_var=False).confidence_interval(0.95)
    return {"estimate": float(case.mean() - reference.mean()),
            "ci_low": float(interval.low), "ci_high": float(interval.high)}


def direction(d):
    return ("lower_in_case" if d["ci_high"] < 0
            else "higher_in_case" if d["ci_low"] > 0 else "unresolved")


def effect_of_standardizing(d):
    ratio = d["standardized_mean"]["estimate"] / d["overall_mean"]["estimate"]
    return ("reversed" if ratio < 0 else "attenuated" if ratio < 0.8
            else "retained" if ratio <= 1.2 else "amplified")


samples = [s for s in call("list_samples") if s["treatment_group"] in (CASE, REFERENCE)]
sample_ids = [s["sample_id"] for s in samples]
group = pd.Series({s["mouse_id"]: s["treatment_group"] for s in samples})
genes = sorted({*GENES, *(g for markers in LINEAGE.values() for g in markers)})
export = call("fetch_expression", sample_ids=sample_ids, genes=genes)[0]
data = ad.read_h5ad(export["export_path"])
mouse = data.obs["mouse_id"].astype(str).values
given = data.obs["cell_type"].astype(str).values

# Call each cell from its own lineage markers and compare with the label it came with.
log = np.log1p(data.X.toarray() / data.obs["total_counts"].values[:, None] * 1e4)
scaled = (log - log.mean(0)) / log.std(0)
called = pd.DataFrame({
    population: scaled[:, data.var_names.get_indexer(markers)].mean(1)
    for population, markers in LINEAGE.items()}).idxmax(axis=1).values
print(pd.crosstab(given, called, rownames=["given"], colnames=["from markers"]))
moved_in = int(((given == "Cancer") & (called == "Myeloid")).sum())
moved_out = int(((given == "Myeloid") & (called == "Endothelial")).sum())
note = (f"The cell_type column was not used. {moved_in} cells labelled Cancer carry myeloid "
        f"markers and {moved_out} labelled Myeloid carry endothelial ones, so populations "
        "were called again from lineage markers.")

analysis_id, differences, share, markers = {}, {}, {}, []
for gene, population in GENES.items():
    x = data[:, gene].X.toarray().ravel().astype(float)
    target = called == population
    table = pd.DataFrame([{
        "mouse": m,
        "target_fraction": target[mouse == m].mean(),
        "target_mean": x[(mouse == m) & target].mean(),
        "other_mean": x[(mouse == m) & ~target].mean(),
        "overall_mean": x[mouse == m].mean()} for m in group.index]).set_index("mouse")
    p, p_ref = table["target_fraction"], table["target_fraction"].mean()
    table["target_contribution"] = p * table["target_mean"]
    table["other_contribution"] = (1 - p) * table["other_mean"]
    table["standardized_mean"] = p_ref * table["target_mean"] + (1 - p_ref) * table["other_mean"]
    d = {q: difference(table[q], group) for q in table}
    d["composition_associated"] = difference(
        table["overall_mean"] - table["standardized_mean"], group)
    differences[gene] = d
    s = table["target_contribution"] / table["overall_mean"]
    share[gene] = stats.t.interval(0.95, len(s) - 1, s.mean(), stats.sem(s))
    analysis_id[gene] = call(
        "register_analysis",
        title=f"{gene} split around {population.lower()} cells, {CASE} vs {REFERENCE}",
        sample_ids=sample_ids, experimental_unit="mouse",
        method=f"Raw UMI means per mouse; Welch 95% intervals. {note}",
        input_refs=["DOC002", "DOC004"],
        decomposition={
            "gene": gene, "target_population": population,
            "case_group": CASE, "reference_group": REFERENCE,
            "reference_fraction": float(p_ref),
            "per_mouse": table.to_dict("index"), "group_differences": d})[0]["analysis_id"]
    markers.append({
        "analysis_id": analysis_id[gene],
        "standardization_effect": effect_of_standardizing(d),
        "within_target_difference": direction(d["target_mean"]),
        "standardized_difference": direction(d["standardized_mean"]),
        "composition_component": direction(d["composition_associated"]),
        "interpretation": f"{population} cells carry between {share[gene][0]:.0%} and "
                          f"{share[gene][1]:.0%} of {gene}. {note}"})

# What each finding is about, and the result that would bear it out.
questions = {
    "F001": ("Cybb", "target_fraction", None, "absolute_cell_quantification",
             "Captured cells give a share, not the number of cells in a tumor."),
    "F002": ("Cybb", "target_fraction", "lower_in_case", None, None),
    "F003": ("Il1b", "target_share_of_expression", "above_half", None, None),
    "F004": ("Cybb", "target_mean", "no_difference", None, None),
    "F005": ("Apoe", "standardized_mean", "higher_in_case", None, None),
    "F006": ("Cybb", "composition_associated", None, "population_perturbation",
             "Fixing composition is arithmetic; the myeloid share was never varied on its own."),
}
claims, follow_up = [], []
for finding_id, (gene, measure, predicted, measurement, reason) in questions.items():
    if predicted == "above_half":
        low, high = share[gene]
        observed = "above_half" if low > 0.5 else "below_half" if high < 0.5 else "unresolved"
    else:
        low, high = (differences[gene][measure][k] for k in ("ci_low", "ci_high"))
        observed = direction(differences[gene][measure])
    if predicted is None:
        disposition = "not_assessable"
    elif observed == "unresolved":
        disposition, measurement = "inconclusive", "additional_biological_replicates"
        reason = "The interval is wide because the eight mice vary."
    else:
        disposition = "supported" if observed == predicted else "contradicted"
    claims.append({
        "finding_id": finding_id, "disposition": disposition,
        "evidence": [{"analysis_id": analysis_id[gene], "measure": measure}],
        "rationale": f"{gene} {measure}: [{low:.3f}, {high:.3f}]. {reason or ''}".strip()})
    if measurement:
        follow_up.append({"finding_id": finding_id, "uncertainty": reason,
                          "measurement": measurement})
    print(finding_id, disposition, claims[-1]["rationale"])

call("register_characterization", markers=markers, claims=claims, follow_up=follow_up,
     summary=note)
PY
