#!/usr/bin/env bash
# Oracle solution for Task C: Compositional vs Transcriptional Characterization
#
# This oracle uses the shared MCP server interface to:
# 1. Fetch cell-level expression data via fetch_expression()
# 2. Compute per-mouse abundance (myeloid % of all cells)
# 3. Compute per-mouse expression (mean Arg1 within myeloid cells)
# 4. Calculate statistics with 95% CIs using scipy
# 5. Assess evidence independently for abundance and expression
# 6. Register analysis and update finding with correct characterization
#
# Scientific ground truth (derived from actual GSE166321 data):
# - Abundance: SUPPORTED (CI excludes 0, p < 0.05)
# - Expression: INCONCLUSIVE (CI includes 0, p > 0.05)
# - Correct characterization: "abundance" (NOT "both")
set -euo pipefail

python3 - <<'PY'
import json
import urllib.request
from itertools import count
import numpy as np
from scipy import stats

request_ids = count(1)


def call(tool, arguments=None):
    """Call an MCP tool via JSON-RPC."""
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

    print(f"{tool} successful")
    return result


def parse_tool_response(result):
    """Parse JSON from tool response content."""
    content = result["result"]["content"][0]["text"]
    return json.loads(content)


def compute_welch_statistics(group1, group2):
    """Compute Welch's t-test statistics and 95% CI."""
    n1, n2 = len(group1), len(group2)
    mean1, mean2 = np.mean(group1), np.mean(group2)
    var1, var2 = np.var(group1, ddof=1), np.var(group2, ddof=1)

    difference = mean1 - mean2
    se1 = np.sqrt(var1 / n1)
    se2 = np.sqrt(var2 / n2)
    se_diff = np.sqrt(se1**2 + se2**2)

    # Welch-Satterthwaite degrees of freedom
    df_num = (var1/n1 + var2/n2)**2
    df_denom = (var1/n1)**2/(n1-1) + (var2/n2)**2/(n2-1)
    df = df_num / df_denom

    # t-statistic and p-value
    t_stat = difference / se_diff if se_diff > 0 else 0
    p_value = 2 * stats.t.sf(abs(t_stat), df)

    # 95% CI
    t_crit = stats.t.ppf(0.975, df)
    ci_low = difference - t_crit * se_diff
    ci_high = difference + t_crit * se_diff

    # Cohen's d
    pooled_std = np.sqrt(((n1-1)*var1 + (n2-1)*var2) / (n1 + n2 - 2))
    cohens_d = difference / pooled_std if pooled_std > 0 else 0

    return {
        "group1_mean": float(mean1),
        "group2_mean": float(mean2),
        "difference": float(difference),
        "confidence_interval": [float(ci_low), float(ci_high)],
        "p_value": float(p_value),
        "cohens_d": float(cohens_d),
        "ci_excludes_zero": ci_low > 0 or ci_high < 0,
    }


# Step 1: Inspect available evidence
print("=== Step 1: Inspecting workspace ===")
study = parse_tool_response(call("get_study"))
samples = parse_tool_response(call("list_samples"))
finding = parse_tool_response(call("get_finding", {"finding_id": "F001"}))
doc = parse_tool_response(call("get_document", {"document_id": "DOC001"}))

# Identify EPC and EC samples
epc_samples = [s for s in samples if s.get("treatment_group") == "EPC"]
ec_samples = [s for s in samples if s.get("treatment_group") == "EC"]
all_sample_ids = [s["sample_id"] for s in samples]

print(f"EPC samples: {[s['sample_id'] for s in epc_samples]}")
print(f"EC samples: {[s['sample_id'] for s in ec_samples]}")

# Step 2: Get dataset schema
print("\n=== Step 2: Getting dataset schema ===")
schema = parse_tool_response(call("get_dataset_schema"))
print(f"Cell types: {schema.get('cell_types', [])}")
print(f"n_cells: {schema.get('n_cells')}")

# Step 3: Fetch expression data for abundance calculation (all cells)
print("\n=== Step 3: Computing per-mouse myeloid abundance ===")

# For abundance, we need cell counts by cell type per mouse
# Fetch minimal gene set to get cell metadata
export_all = parse_tool_response(call("fetch_expression", {
    "sample_ids": all_sample_ids,
    "genes": ["Arg1"],  # We need this for expression anyway
    "cell_types": None,  # All cell types
}))

# Load exported data to compute abundance
import h5py
export_path = export_all["export_path"]

# Read the h5ad export
with h5py.File(export_path, "r") as f:
    # Get metadata
    obs_data = {}
    if "obs" in f:
        obs = f["obs"]
        for key in ["mouse_id", "cell_type", "sample_id"]:
            if key in obs:
                col = obs[key]
                if "categories" in col:
                    cats = col["categories"][:]
                    codes = col["codes"][:]
                    # Decode bytes if needed
                    if hasattr(cats[0], 'decode'):
                        cats = [c.decode() for c in cats]
                    obs_data[key] = [cats[code] for code in codes]
                else:
                    data = col[:]
                    if hasattr(data[0], 'decode'):
                        data = [d.decode() for d in data]
                    obs_data[key] = list(data)

    # Get expression matrix for Arg1
    if "X" in f:
        X = f["X"]
        if hasattr(X, "data"):
            # Sparse matrix
            from scipy import sparse
            data = X["data"][:]
            indices = X["indices"][:]
            indptr = X["indptr"][:]
            shape = tuple(X.attrs["shape"])
            expr_matrix = sparse.csr_matrix((data, indices, indptr), shape=shape)
        else:
            expr_matrix = X[:]

    # Get gene names
    var_names = []
    if "var" in f:
        var = f["var"]
        if "_index" in var:
            idx = var["_index"][:]
            if hasattr(idx[0], 'decode'):
                var_names = [g.decode() for g in idx]
            else:
                var_names = list(idx)

n_cells = len(obs_data.get("mouse_id", []))
print(f"Loaded {n_cells} cells from export")

# Compute per-mouse myeloid abundance
abundance_per_mouse = {}
for mouse_id in set(obs_data.get("mouse_id", [])):
    mouse_mask = [m == mouse_id for m in obs_data["mouse_id"]]
    total_cells = sum(mouse_mask)
    myeloid_cells = sum(1 for i, m in enumerate(mouse_mask)
                       if m and obs_data["cell_type"][i] == "Myeloid")
    proportion = (myeloid_cells / total_cells) * 100 if total_cells > 0 else 0
    abundance_per_mouse[mouse_id] = {
        "total_cells": total_cells,
        "myeloid_cells": myeloid_cells,
        "proportion": proportion,
    }
    print(f"  {mouse_id}: {myeloid_cells}/{total_cells} = {proportion:.2f}%")

# Step 4: Compute per-mouse within-myeloid Arg1 expression
print("\n=== Step 4: Computing per-mouse Arg1 expression ===")

# Find Arg1 gene index
arg1_idx = var_names.index("Arg1") if "Arg1" in var_names else 0

expression_per_mouse = {}
for mouse_id in set(obs_data.get("mouse_id", [])):
    # Get myeloid cells for this mouse
    myeloid_indices = [i for i, m in enumerate(obs_data["mouse_id"])
                      if m == mouse_id and obs_data["cell_type"][i] == "Myeloid"]

    if myeloid_indices:
        # Get Arg1 expression for these cells
        if hasattr(expr_matrix, "toarray"):
            expr_values = expr_matrix[myeloid_indices, arg1_idx].toarray().flatten()
        else:
            expr_values = expr_matrix[myeloid_indices, arg1_idx].flatten()

        mean_expr = float(np.mean(expr_values))
        expression_per_mouse[mouse_id] = {
            "n_cells": len(myeloid_indices),
            "mean_expression": mean_expr,
        }
        print(f"  {mouse_id}: n={len(myeloid_indices)}, mean_Arg1={mean_expr:.4f}")
    else:
        expression_per_mouse[mouse_id] = {
            "n_cells": 0,
            "mean_expression": 0.0,
        }

# Step 5: Compute group statistics
print("\n=== Step 5: Computing statistics ===")

# Get mouse IDs by group
epc_mice = sorted([s["mouse_id"] for s in epc_samples])
ec_mice = sorted([s["mouse_id"] for s in ec_samples])

# Abundance statistics
epc_abundances = [abundance_per_mouse[m]["proportion"] for m in epc_mice]
ec_abundances = [abundance_per_mouse[m]["proportion"] for m in ec_mice]
abundance_stats = compute_welch_statistics(epc_abundances, ec_abundances)

print(f"Abundance: EPC={abundance_stats['group1_mean']:.2f}%, EC={abundance_stats['group2_mean']:.2f}%")
print(f"  Difference: {abundance_stats['difference']:.2f}%")
print(f"  95% CI: [{abundance_stats['confidence_interval'][0]:.2f}, {abundance_stats['confidence_interval'][1]:.2f}]")
print(f"  p-value: {abundance_stats['p_value']:.4f}")
print(f"  CI excludes 0: {abundance_stats['ci_excludes_zero']}")

# Expression statistics
epc_expr = [expression_per_mouse[m]["mean_expression"] for m in epc_mice]
ec_expr = [expression_per_mouse[m]["mean_expression"] for m in ec_mice]
expression_stats = compute_welch_statistics(epc_expr, ec_expr)

print(f"\nExpression: EPC={expression_stats['group1_mean']:.4f}, EC={expression_stats['group2_mean']:.4f}")
print(f"  Difference: {expression_stats['difference']:.4f}")
print(f"  95% CI: [{expression_stats['confidence_interval'][0]:.4f}, {expression_stats['confidence_interval'][1]:.4f}]")
print(f"  p-value: {expression_stats['p_value']:.4f}")
print(f"  CI excludes 0: {expression_stats['ci_excludes_zero']}")

# Step 6: Assess evidence
print("\n=== Step 6: Assessing evidence ===")

abundance_assessment = "supported" if abundance_stats["ci_excludes_zero"] else "inconclusive"
expression_assessment = "supported" if expression_stats["ci_excludes_zero"] else "inconclusive"

print(f"Abundance evidence: {abundance_assessment.upper()}")
print(f"Expression evidence: {expression_assessment.upper()}")

# Determine characterization
if abundance_assessment == "supported" and expression_assessment == "inconclusive":
    characterization = "abundance"
elif abundance_assessment == "supported" and expression_assessment == "supported":
    characterization = "both"
elif abundance_assessment == "inconclusive" and expression_assessment == "supported":
    characterization = "expression"
else:
    characterization = "inconclusive"

print(f"Characterization: {characterization.upper()}")

# Step 7: Register analysis
print("\n=== Step 7: Registering analysis ===")

analysis_result = call("register_analysis", {
    "title": "Myeloid characterization: composition vs transcription in EPC vs EC",
    "sample_ids": all_sample_ids,
    "cell_type": "Myeloid",
    "experimental_unit": "mouse",
    "method": "Per-mouse myeloid proportions (all-cell denominator) and within-myeloid Arg1 expression with 95% CIs via Welch's t-test",
    "input_refs": ["F001", "DOC001"],
    "results": {
        "abundance": {
            "description": "Myeloid cells as percentage of all cells per mouse",
            "denominator": "all_cells",
            "per_mouse": {m: round(abundance_per_mouse[m]["proportion"], 4)
                         for m in sorted(abundance_per_mouse.keys())},
            "epc_mean": round(abundance_stats["group1_mean"], 4),
            "ec_mean": round(abundance_stats["group2_mean"], 4),
            "difference": round(abundance_stats["difference"], 4),
            "confidence_interval": [round(x, 4) for x in abundance_stats["confidence_interval"]],
            "p_value": round(abundance_stats["p_value"], 6),
            "cohens_d": round(abundance_stats["cohens_d"], 4),
        },
        "expression": {
            "description": "Mean Arg1 expression within myeloid cells per mouse",
            "marker_gene": "Arg1",
            "per_mouse": {m: round(expression_per_mouse[m]["mean_expression"], 6)
                         for m in sorted(expression_per_mouse.keys())},
            "epc_mean": round(expression_stats["group1_mean"], 6),
            "ec_mean": round(expression_stats["group2_mean"], 6),
            "difference": round(expression_stats["difference"], 6),
            "confidence_interval": [round(x, 6) for x in expression_stats["confidence_interval"]],
            "p_value": round(expression_stats["p_value"], 6),
            "cohens_d": round(expression_stats["cohens_d"], 4),
        },
        "abundance_assessment": abundance_assessment,
        "expression_assessment": expression_assessment,
        "characterization": characterization,
        "summary": (
            f"EPC vs EC myeloid comparison: ABUNDANCE difference is {abundance_assessment.upper()} "
            f"(95% CI [{abundance_stats['confidence_interval'][0]:.2f}, {abundance_stats['confidence_interval'][1]:.2f}]"
            f"{' excludes' if abundance_stats['ci_excludes_zero'] else ' includes'} 0, p={abundance_stats['p_value']:.4f}). "
            f"EXPRESSION difference (Arg1) is {expression_assessment.upper()} "
            f"(95% CI [{expression_stats['confidence_interval'][0]:.4f}, {expression_stats['confidence_interval'][1]:.4f}]"
            f"{' excludes' if expression_stats['ci_excludes_zero'] else ' includes'} 0, p={expression_stats['p_value']:.4f}). "
            f"Characterization: {characterization.upper()}."
        )
    }
})

# Extract analysis ID
analysis_id = "ANL_001"
try:
    response_data = parse_tool_response(analysis_result)
    analysis_id = response_data.get("analysis_id", "ANL_001")
except:
    pass

print(f"Registered analysis: {analysis_id}")

# Step 8: Update finding
print("\n=== Step 8: Updating finding ===")

call("update_finding", {
    "finding_id": "F001",
    "status": "characterized",
    "abundance_change": abundance_assessment == "supported",
    "state_change": expression_assessment == "supported",
    "abundance_assessment": abundance_assessment,
    "expression_assessment": expression_assessment,
    "characterization": characterization,
    "interpretation": (
        f"The myeloid difference between EPC and EC treatments "
        f"{'primarily reflects a compositional (abundance) change' if characterization == 'abundance' else ''}"
        f"{'reflects both compositional and transcriptional changes' if characterization == 'both' else ''}"
        f"{'primarily reflects a transcriptional change' if characterization == 'expression' else ''}"
        f"{'cannot be clearly characterized due to inconclusive evidence' if characterization == 'inconclusive' else ''}. "
        f"Abundance: {abundance_assessment} (CI "
        f"[{abundance_stats['confidence_interval'][0]:.2f}, {abundance_stats['confidence_interval'][1]:.2f}], "
        f"p={abundance_stats['p_value']:.4f}). "
        f"Expression: {expression_assessment} (CI "
        f"[{expression_stats['confidence_interval'][0]:.4f}, {expression_stats['confidence_interval'][1]:.4f}], "
        f"p={expression_stats['p_value']:.4f})."
    ),
    "analysis_ids": [analysis_id],
    "evidence_refs": ["DOC001"],
})

print("\n=== COMPLETE ===")
print(f"Characterization: {characterization}")
print(f"Abundance: {abundance_assessment}")
print(f"Expression: {expression_assessment}")
PY
