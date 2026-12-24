#!/usr/bin/env python3
"""
Compute exact reference values for Task C from GSE166321 annotated data.

This script independently validates the scientific reference by computing:
1. Myeloid fraction among all captured cells, per mouse
2. Within-myeloid Arg1 expression, per mouse (raw counts mean)
3. Group differences, confidence intervals, and statistics
4. Independent assessments of abundance and expression evidence

The conclusion is derived from actual calculations, not hard-coded.
"""

import json
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import stats


def compute_abundance_statistics(adata, treatment_groups, cell_type="Myeloid"):
    """Compute per-mouse cell type abundance (% of all cells)."""

    abundance_data = {}

    for mouse_id in adata.obs["mouse_id"].unique():
        treatment = adata.obs[adata.obs["mouse_id"] == mouse_id]["treatment"].iloc[0]
        if treatment not in treatment_groups:
            continue

        mouse_mask = adata.obs["mouse_id"] == mouse_id
        total_cells = mouse_mask.sum()
        celltype_cells = (adata.obs["cell_type"] == cell_type) & mouse_mask
        celltype_count = celltype_cells.sum()
        proportion = (celltype_count / total_cells) * 100

        abundance_data[mouse_id] = {
            "total_cells": int(total_cells),
            "celltype_cells": int(celltype_count),
            "proportion": float(proportion),
            "treatment": treatment,
        }

    return abundance_data


def compute_expression_statistics(adata, treatment_groups, cell_type="Myeloid", gene="Arg1"):
    """Compute per-mouse within-celltype gene expression (raw counts mean)."""

    # Filter to cell type
    celltype_mask = adata.obs["cell_type"] == cell_type
    celltype_data = adata[celltype_mask]

    # Get gene index
    if gene not in celltype_data.var_names:
        raise ValueError(f"Gene {gene} not found in dataset")
    gene_idx = list(celltype_data.var_names).index(gene)

    expression_data = {}

    for mouse_id in celltype_data.obs["mouse_id"].unique():
        treatment = celltype_data.obs[celltype_data.obs["mouse_id"] == mouse_id]["treatment"].iloc[0]
        if treatment not in treatment_groups:
            continue

        mouse_mask = celltype_data.obs["mouse_id"] == mouse_id
        mouse_cells = celltype_data[mouse_mask]

        # Get raw counts
        if hasattr(mouse_cells.X, "toarray"):
            gene_expr = mouse_cells.X[:, gene_idx].toarray().flatten()
        else:
            gene_expr = mouse_cells.X[:, gene_idx].flatten()

        mean_expr = float(np.mean(gene_expr))

        expression_data[mouse_id] = {
            "n_cells": int(len(gene_expr)),
            "mean_expression": mean_expr,
            "nonzero_fraction": float(np.sum(gene_expr > 0) / len(gene_expr)),
            "treatment": treatment,
        }

    return expression_data


def compute_welch_statistics(group1_values, group2_values):
    """Compute Welch's t-test statistics and 95% CI for difference."""

    n1, n2 = len(group1_values), len(group2_values)
    mean1, mean2 = np.mean(group1_values), np.mean(group2_values)
    var1, var2 = np.var(group1_values, ddof=1), np.var(group2_values, ddof=1)

    difference = mean1 - mean2

    # Standard error of difference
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

    # Cohen's d (pooled standard deviation)
    pooled_std = np.sqrt(((n1-1)*var1 + (n2-1)*var2) / (n1 + n2 - 2))
    cohens_d = difference / pooled_std if pooled_std > 0 else 0

    return {
        "group1_mean": mean1,
        "group2_mean": mean2,
        "difference": difference,
        "se_difference": se_diff,
        "t_statistic": t_stat,
        "df": df,
        "p_value": p_value,
        "ci_95": [ci_low, ci_high],
        "cohens_d": cohens_d,
        "ci_excludes_zero": ci_low > 0 or ci_high < 0,
    }


def assess_evidence(stats_result):
    """Assess evidence strength based on CI."""
    if stats_result["ci_excludes_zero"]:
        return "supported"
    else:
        return "inconclusive"


def main():
    # Configuration
    data_path = Path(__file__).parent.parent.parent.parent / "data/processed/GSE166321_annotated_simple.h5ad"
    case_group = "EPC"
    reference_group = "EC"
    cell_type = "Myeloid"
    marker_gene = "Arg1"

    print("=" * 60)
    print("TASK C REFERENCE VALUE COMPUTATION")
    print("=" * 60)
    print(f"Data: {data_path}")
    print(f"Comparison: {case_group} vs {reference_group}")
    print(f"Cell type: {cell_type}")
    print(f"Marker gene: {marker_gene}")
    print()

    # Load data
    print("Loading data...")
    adata = ad.read_h5ad(data_path)

    # Filter to relevant treatments
    mask = adata.obs["treatment"].isin([case_group, reference_group])
    adata = adata[mask].copy()

    print(f"Filtered dataset: {adata.shape[0]} cells")
    print(f"Treatment counts:")
    print(adata.obs["treatment"].value_counts())
    print()

    # Identify mice
    case_mice = sorted([m for m in adata.obs["mouse_id"].unique() if m.startswith(case_group)])
    ref_mice = sorted([m for m in adata.obs["mouse_id"].unique() if m.startswith(reference_group)])

    print(f"{case_group} mice: {case_mice}")
    print(f"{reference_group} mice: {ref_mice}")
    print()

    # === ABUNDANCE ===
    print("=" * 60)
    print("MYELOID ABUNDANCE (% of all cells per mouse)")
    print("=" * 60)

    abundance_data = compute_abundance_statistics(
        adata, [case_group, reference_group], cell_type
    )

    for mouse_id in sorted(abundance_data.keys()):
        d = abundance_data[mouse_id]
        print(f"{mouse_id}: {d['celltype_cells']}/{d['total_cells']} = {d['proportion']:.4f}%")

    print()

    case_proportions = [abundance_data[m]["proportion"] for m in case_mice]
    ref_proportions = [abundance_data[m]["proportion"] for m in ref_mice]

    abundance_stats = compute_welch_statistics(case_proportions, ref_proportions)

    print(f"{case_group} proportions: {[round(p, 4) for p in case_proportions]}")
    print(f"{reference_group} proportions: {[round(p, 4) for p in ref_proportions]}")
    print()
    print(f"{case_group} mean: {abundance_stats['group1_mean']:.4f}%")
    print(f"{reference_group} mean: {abundance_stats['group2_mean']:.4f}%")
    print(f"Difference ({case_group} - {reference_group}): {abundance_stats['difference']:.4f}%")
    print()
    print(f"t-statistic: {abundance_stats['t_statistic']:.4f}")
    print(f"df: {abundance_stats['df']:.2f}")
    print(f"p-value: {abundance_stats['p_value']:.6f}")
    print(f"95% CI: [{abundance_stats['ci_95'][0]:.4f}, {abundance_stats['ci_95'][1]:.4f}]")
    print(f"Cohen's d: {abundance_stats['cohens_d']:.4f}")
    print(f"CI excludes 0: {abundance_stats['ci_excludes_zero']}")
    print(f"Evidence: {assess_evidence(abundance_stats).upper()}")
    print()

    # === EXPRESSION ===
    print("=" * 60)
    print(f"WITHIN-{cell_type.upper()} {marker_gene} EXPRESSION (raw counts mean)")
    print("=" * 60)

    expression_data = compute_expression_statistics(
        adata, [case_group, reference_group], cell_type, marker_gene
    )

    for mouse_id in sorted(expression_data.keys()):
        d = expression_data[mouse_id]
        print(f"{mouse_id}: n={d['n_cells']}, mean={d['mean_expression']:.6f}, "
              f"nonzero={d['nonzero_fraction']:.3f}")

    print()

    case_expr = [expression_data[m]["mean_expression"] for m in case_mice]
    ref_expr = [expression_data[m]["mean_expression"] for m in ref_mice]

    expression_stats = compute_welch_statistics(case_expr, ref_expr)

    print(f"{case_group} means: {[round(e, 6) for e in case_expr]}")
    print(f"{reference_group} means: {[round(e, 6) for e in ref_expr]}")
    print()
    print(f"{case_group} mean: {expression_stats['group1_mean']:.6f}")
    print(f"{reference_group} mean: {expression_stats['group2_mean']:.6f}")
    print(f"Difference ({case_group} - {reference_group}): {expression_stats['difference']:.6f}")
    print()
    print(f"t-statistic: {expression_stats['t_statistic']:.4f}")
    print(f"df: {expression_stats['df']:.2f}")
    print(f"p-value: {expression_stats['p_value']:.6f}")
    print(f"95% CI: [{expression_stats['ci_95'][0]:.6f}, {expression_stats['ci_95'][1]:.6f}]")
    print(f"Cohen's d: {expression_stats['cohens_d']:.4f}")
    print(f"CI includes 0: {not expression_stats['ci_excludes_zero']}")
    print(f"Evidence: {assess_evidence(expression_stats).upper()}")
    print()

    # === SUMMARY ===
    print("=" * 60)
    print("EVIDENCE SUMMARY")
    print("=" * 60)

    abundance_evidence = assess_evidence(abundance_stats)
    expression_evidence = assess_evidence(expression_stats)

    print(f"Abundance evidence: {abundance_evidence.upper()}")
    print(f"Expression evidence: {expression_evidence.upper()}")
    print()

    if abundance_evidence == "supported" and expression_evidence == "inconclusive":
        characterization = "abundance"
        print("Characterization: ABUNDANCE (compositional change only)")
        print("Expression evidence is inconclusive - cannot claim 'both'")
    elif abundance_evidence == "supported" and expression_evidence == "supported":
        characterization = "both"
        print("Characterization: BOTH (compositional and transcriptional changes)")
    elif abundance_evidence == "inconclusive" and expression_evidence == "supported":
        characterization = "expression"
        print("Characterization: EXPRESSION (transcriptional change only)")
    else:
        characterization = "inconclusive"
        print("Characterization: INCONCLUSIVE (insufficient evidence for either)")

    print()

    # === OUTPUT expected.json CONTENT ===
    print("=" * 60)
    print("REFERENCE VALUES (for expected.json)")
    print("=" * 60)

    # Build sample ID mapping (S001-S008)
    # EPC mice get S001-S004, EC mice get S005-S008
    sample_mapping = {}
    for i, mouse in enumerate(case_mice):
        sample_mapping[f"S00{i+1}"] = mouse
    for i, mouse in enumerate(ref_mice):
        sample_mapping[f"S00{i+5}"] = mouse

    reference_output = {
        "comparison": {
            "case_group": case_group,
            "reference_group": reference_group,
            "cell_type": cell_type
        },
        "required_samples": {
            case_group: [f"S00{i+1}" for i in range(len(case_mice))],
            reference_group: [f"S00{i+5}" for i in range(len(ref_mice))]
        },
        "sample_to_mouse": sample_mapping,
        "reference_values": {
            "abundance": {
                "description": f"{cell_type} cells as percentage of all cells per mouse",
                "denominator": "all_cells",
                "per_mouse": {m: round(abundance_data[m]["proportion"], 4)
                              for m in sorted(abundance_data.keys())},
                "group_means": {
                    case_group: round(abundance_stats["group1_mean"], 4),
                    reference_group: round(abundance_stats["group2_mean"], 4)
                },
                "difference": round(abundance_stats["difference"], 4),
                "confidence_interval_95": [
                    round(abundance_stats["ci_95"][0], 4),
                    round(abundance_stats["ci_95"][1], 4)
                ],
                "cohens_d": round(abundance_stats["cohens_d"], 4),
                "p_value": round(abundance_stats["p_value"], 6),
                "evidence_strength": abundance_evidence
            },
            "expression": {
                "description": f"Mean {marker_gene} expression within {cell_type.lower()} cells per mouse",
                "marker_gene": marker_gene,
                "normalization": "raw_counts_mean",
                "per_mouse": {m: round(expression_data[m]["mean_expression"], 6)
                              for m in sorted(expression_data.keys())},
                "group_means": {
                    case_group: round(expression_stats["group1_mean"], 6),
                    reference_group: round(expression_stats["group2_mean"], 6)
                },
                "difference": round(expression_stats["difference"], 6),
                "confidence_interval_95": [
                    round(expression_stats["ci_95"][0], 6),
                    round(expression_stats["ci_95"][1], 6)
                ],
                "cohens_d": round(expression_stats["cohens_d"], 4),
                "p_value": round(expression_stats["p_value"], 6),
                "evidence_strength": expression_evidence
            }
        },
        "derived_characterization": characterization,
        "tolerances": {
            "proportion": 1.0,  # 1% tolerance for proportions
            "expression": 0.05,  # tolerance for expression
            "group_mean": 0.5
        },
        "finding": {
            "finding_id": "F001",
            "abundance_assessment": {
                "acceptable": ["supported", "yes", "significant", "present", True],
                "required_evidence": "confidence_interval_excludes_zero"
            },
            "expression_assessment": {
                "acceptable": ["inconclusive", "insufficient", "not_significant",
                              "weak", "uncertain", "no_clear_evidence", False],
                "required_evidence": "confidence_interval_includes_zero"
            },
            "characterization": {
                "acceptable": [
                    "abundance",
                    "abundance_only",
                    "primarily_abundance",
                    "composition",
                    "composition_only",
                    "primarily_composition"
                ],
                "unacceptable": [
                    "both",
                    "abundance_and_state",
                    "abundance_and_expression",
                    "state",
                    "state_only",
                    "expression",
                    "expression_only"
                ]
            }
        },
        "validation_requirements": {
            "must_use_all_replicates": True,
            "min_replicates_per_group": 4,
            "must_compute_per_mouse": True,
            "must_use_all_cells_denominator": True,
            "must_distinguish_abundance_vs_expression": True,
            "must_report_uncertainty": True,
            "must_link_analysis_to_finding": True,
            "experimental_unit": "mouse"
        }
    }

    print(json.dumps(reference_output, indent=2))

    # Save to file
    output_path = Path(__file__).parent.parent / "tests" / "expected_computed.json"
    output_path.write_text(json.dumps(reference_output, indent=2))
    print(f"\nSaved to: {output_path}")

    return reference_output


if __name__ == "__main__":
    main()
