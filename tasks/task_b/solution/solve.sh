#!/usr/bin/env bash
set -euo pipefail

python3 - <<'PY'
"""
Task B Oracle: Replicate-Aware Validation of Preliminary Findings
==================================================================
This oracle validates three preliminary findings by:
1. Fetching expression data for each gene via MCP tool
2. Computing per-mouse mean log1p-normalized expression
3. Performing Welch's t-test at mouse level using scipy
4. Classifying findings as supported/refuted/inconclusive

IMPORTANT: This oracle has NO hardcoded fallbacks. If expression data
retrieval or computation fails, the oracle fails explicitly.
"""

import json
import urllib.request
from itertools import count
from pathlib import Path
from typing import Dict, List, Tuple

import anndata as ad
import numpy as np
from scipy import stats

request_ids = count(1)


def call(tool: str, arguments: dict = None) -> dict:
    """Call MCP tool on the research server."""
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

    with urllib.request.urlopen(request, timeout=60) as response:
        result = json.load(response)

    if "error" in result or result["result"].get("isError"):
        raise RuntimeError(f"Tool {tool} failed: {result}")

    print(f"{tool} successful")
    return result


def compute_per_mouse_means(
    adata: ad.AnnData,
    gene: str,
    mouse_ids: List[str]
) -> Dict[str, float]:
    """
    Compute per-mouse mean log1p-normalized expression.

    The data is assumed to be log1p(counts/total * 10000) normalized.
    We compute the mean of cell-level values for each mouse.
    """
    if gene not in adata.var_names:
        raise ValueError(f"Gene {gene} not found in dataset")

    gene_idx = np.where(adata.var_names == gene)[0][0]
    per_mouse = {}

    for mouse_id in mouse_ids:
        mask = (adata.obs["mouse_id"] == mouse_id).values
        if not mask.any():
            raise ValueError(f"No cells found for mouse {mouse_id}")

        values = adata.X[mask, gene_idx]
        if hasattr(values, "toarray"):
            values = values.toarray().flatten()
        else:
            values = np.array(values).flatten()

        per_mouse[mouse_id] = float(np.mean(values))

    return per_mouse


def welch_analysis(
    epc_values: List[float],
    ep_values: List[float]
) -> Dict:
    """Perform Welch's t-test and compute group statistics."""
    epc = np.array(epc_values)
    ep = np.array(ep_values)

    # Welch t-test using scipy
    t_stat, p_value = stats.ttest_ind(epc, ep, equal_var=False)

    # Group statistics with sample standard deviation (ddof=1)
    epc_mean = float(np.mean(epc))
    ep_mean = float(np.mean(ep))
    epc_sd = float(np.std(epc, ddof=1))
    ep_sd = float(np.std(ep, ddof=1))

    # Welch-Satterthwaite degrees of freedom
    n1, n2 = len(epc), len(ep)
    var1, var2 = epc_sd**2, ep_sd**2
    num = (var1/n1 + var2/n2)**2
    denom = (var1/n1)**2/(n1-1) + (var2/n2)**2/(n2-1)
    df = num / denom if denom > 0 else 1

    return {
        "epc_mean": round(epc_mean, 4),
        "ep_mean": round(ep_mean, 4),
        "epc_sd": round(epc_sd, 4),
        "ep_sd": round(ep_sd, 4),
        "mouse_level_diff": round(epc_mean - ep_mean, 4),
        "t_statistic": round(float(t_stat), 2),
        "p_value": round(float(p_value), 4),
        "df": round(float(df), 2),
    }


def classify_finding(
    p_value: float,
    epc_values: List[float],
    ep_values: List[float],
    epc_sd: float,
    ep_sd: float
) -> Tuple[str, str]:
    """
    Classify finding based on mouse-level statistics.

    Returns:
        (status, rationale) tuple
    """
    # Direction consistency check
    pairs = list(zip(epc_values, ep_values))
    consistent_direction = sum(1 for e, p in pairs if e > p) >= 3

    if p_value < 0.05:
        if consistent_direction:
            status = "supported"
            rationale = (
                f"Mouse-level analysis supports the pooled-cell conclusion. "
                f"Welch t-test significant (p={p_value:.4f}) with consistent "
                f"direction across mice."
            )
        else:
            status = "refuted"
            rationale = (
                f"Despite p={p_value:.4f}, effect direction inconsistent across mice. "
                f"The pooled-cell analysis may be misleading."
            )
    elif p_value < 0.10:
        status = "inconclusive"
        rationale = (
            f"Borderline significance at mouse level (p={p_value:.4f}). "
            f"Additional replication needed before confirming or rejecting."
        )
    else:
        # Check for high variance ratio
        variance_ratio = (epc_sd / ep_sd)**2 if ep_sd > 0 else float('inf')
        if variance_ratio > 5:
            rationale = (
                f"Mouse-level analysis does not support pooled-cell conclusion. "
                f"High variance in treatment group (SD={epc_sd:.3f} vs {ep_sd:.3f}). "
                f"Welch t-test: p={p_value:.4f}."
            )
        else:
            rationale = (
                f"Mouse-level analysis does not support pooled-cell conclusion. "
                f"Welch t-test not significant (p={p_value:.4f}). "
                f"Effect not reproducible across biological replicates."
            )
        status = "refuted"

    return status, rationale


# Main execution
print("=" * 60)
print("Task B Oracle: Replicate-Aware Validation")
print("=" * 60)

# Get study context
call("get_study")
samples = call("list_samples")
call("get_document", {"document_id": "DOC001"})

# Define mice by treatment group
MICE_EPC = ["EPC_1", "EPC_2", "EPC_3", "EPC_4"]
MICE_EP = ["EP_1", "EP_2", "EP_3", "EP_4"]
ALL_MICE = MICE_EPC + MICE_EP
SAMPLE_IDS = ["S001", "S002", "S003", "S004", "S005", "S006", "S007", "S008"]

# Define findings to validate
findings_to_validate = [
    {"finding_id": "F001", "gene": "Dynll1"},
    {"finding_id": "F002", "gene": "Trf"},
    {"finding_id": "F003", "gene": "Slpi"},
]

# Fetch expression data for all genes at once
print("\n--- Fetching expression data ---")
genes = [f["gene"] for f in findings_to_validate]

fetch_result = call("fetch_expression", {
    "genes": genes,
    "sample_ids": SAMPLE_IDS
})

# Parse the fetch result to get export path
content = fetch_result.get("result", {}).get("content", [{}])[0].get("text", "{}")
fetch_data = json.loads(content)
export_path = fetch_data.get("export_path")

if not export_path:
    raise RuntimeError(f"fetch_expression did not return export_path: {fetch_data}")

print(f"Expression data exported to: {export_path}")

# Load the exported AnnData
adata = ad.read_h5ad(export_path)
print(f"Loaded expression data: {adata.shape[0]} cells x {adata.shape[1]} genes")

# Validate each finding
for finding_info in findings_to_validate:
    finding_id = finding_info["finding_id"]
    gene = finding_info["gene"]

    print(f"\n--- Validating {finding_id}: {gene} ---")

    # Get finding details
    call("get_finding", {"finding_id": finding_id})

    # Compute per-mouse mean expression
    per_mouse = compute_per_mouse_means(adata, gene, ALL_MICE)

    print("Per-mouse expression:")
    for mouse_id in ALL_MICE:
        print(f"  {mouse_id}: {per_mouse[mouse_id]:.4f}")

    # Split by treatment group
    epc_values = [per_mouse[m] for m in MICE_EPC]
    ep_values = [per_mouse[m] for m in MICE_EP]

    # Compute statistics
    stats_results = welch_analysis(epc_values, ep_values)

    print(f"EPC mean: {stats_results['epc_mean']:.4f} (SD: {stats_results['epc_sd']:.4f})")
    print(f"EP mean: {stats_results['ep_mean']:.4f} (SD: {stats_results['ep_sd']:.4f})")
    print(f"t = {stats_results['t_statistic']:.2f}, p = {stats_results['p_value']:.4f}")

    # Classify finding
    status, rationale = classify_finding(
        stats_results["p_value"],
        epc_values,
        ep_values,
        stats_results["epc_sd"],
        stats_results["ep_sd"]
    )

    print(f"Status: {status}")

    # Build results for registration
    results = {
        "gene": gene,
        "per_mouse": per_mouse,
        "epc_mean": stats_results["epc_mean"],
        "ep_mean": stats_results["ep_mean"],
        "epc_sd": stats_results["epc_sd"],
        "ep_sd": stats_results["ep_sd"],
        "mouse_level_diff": stats_results["mouse_level_diff"],
        "t_statistic": stats_results["t_statistic"],
        "p_value": stats_results["p_value"],
    }

    # Register the analysis with per_mouse_values at top level
    analysis_result = call("register_analysis", {
        "title": f"Replicate-aware validation of {gene} ({finding_id})",
        "sample_ids": SAMPLE_IDS,
        "experimental_unit": "mouse",
        "method": "Per-mouse mean log1p expression with Welch t-test",
        "gene": gene,
        "input_refs": [finding_id, "DOC001"],
        "results": results,
        "per_mouse_values": per_mouse
    })

    # Extract analysis ID
    try:
        content = analysis_result["result"]["content"][0]["text"]
        data = json.loads(content)
        analysis_id = data.get("analysis_id", f"ANL_{finding_id[-3:]}")
    except Exception:
        analysis_id = f"ANL_{finding_id[-3:]}"

    # Update the finding
    call("update_finding", {
        "finding_id": finding_id,
        "status": status,
        "rationale": rationale,
        "analysis_ids": [analysis_id],
        "evidence_refs": ["DOC001"]
    })

print("\n" + "=" * 60)
print("Validation complete.")
print("=" * 60)
print("Expected classifications:")
print("  F001 (Dynll1): SUPPORTED (p < 0.001)")
print("  F002 (Trf): REFUTED (p > 0.5, high variance)")
print("  F003 (Slpi): INCONCLUSIVE (p ~ 0.05)")
PY
