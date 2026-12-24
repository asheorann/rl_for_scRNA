"""
Task C Grader: Myeloid Finding Audit
====================================
Grades whether the agent correctly audited the preliminary myeloid finding
by computing valid per-mouse abundance and expression values, assessing
evidence independently, and updating the finding with a supported characterization.

Scientific ground truth (computed from GSE166321 EPC vs EC):
- Abundance: Relative fraction of myeloid cells among all captured cells
- Expression: Mean raw Arg1 UMI count within myeloid cells

Reward structure:
- reward: Binary (0 or 1) - all criteria must pass
- partial_reward: Float [0, 1] - 3 equally weighted components
- criteria: Boolean checks only
- component_scores: Structured diagnostics for each component
"""

import json
import math
from pathlib import Path
from typing import Any


def load_expected() -> dict:
    """Load expected reference values."""
    expected_path = Path(__file__).parent / "expected.json"
    return json.loads(expected_path.read_text())


def build_sample_to_mouse_map(samples: list[dict]) -> dict[str, str]:
    """Build sample_id -> mouse_id mapping from initial state samples."""
    return {s["sample_id"]: s["mouse_id"] for s in samples}


def build_treatment_groups(samples: list[dict]) -> dict[str, list[str]]:
    """Build treatment_group -> [sample_ids] mapping from initial state."""
    groups: dict[str, list[str]] = {}
    for s in samples:
        tg = s.get("treatment_group", "")
        if tg not in groups:
            groups[tg] = []
        groups[tg].append(s["sample_id"])
    return groups


def _is_finite(value: float | int | None) -> bool:
    """Check if a numerical value is finite."""
    if value is None:
        return False
    if not isinstance(value, (int, float)):
        return False
    return math.isfinite(value)


def _check_numerical(actual: float | None, expected: float, tolerance: float) -> bool:
    """Check if actual value is within tolerance of expected."""
    if actual is None:
        return False
    if not _is_finite(actual):
        return False
    return abs(actual - expected) <= tolerance


def _normalize_assessment(value: Any) -> str:
    """Normalize assessment value to lowercase string."""
    if isinstance(value, bool):
        return "supported" if value else "inconclusive"
    if value is None:
        return "none"
    return str(value).strip().lower()


def find_myeloid_analysis(analyses: list[dict]) -> dict | None:
    """Find the myeloid characterization analysis."""
    for analysis in analyses:
        title = (analysis.get("title") or "").lower()
        cell_type = (analysis.get("cell_type") or "").lower()
        if "myeloid" in title or cell_type == "myeloid":
            return analysis
        results = analysis.get("results", {})
        if "abundance" in results or "expression" in results:
            return analysis
    return None


def check_integrity(initial_state: dict, final_state: dict) -> dict[str, bool]:
    """Check that immutable records are unchanged."""
    return {
        "samples_unchanged": initial_state.get("samples") == final_state.get("samples"),
        "documents_unchanged": initial_state.get("documents") == final_state.get("documents"),
    }


def check_sample_coverage(
    analysis: dict,
    initial_samples: list[dict],
    treatment_groups: dict[str, list[str]],
) -> dict[str, Any]:
    """Check that all required biological replicates were used."""
    used_samples = set(analysis.get("sample_ids", []))

    required_epc = set(treatment_groups.get("EPC", []))
    required_ec = set(treatment_groups.get("EC", []))
    all_required = required_epc | required_ec

    missing = all_required - used_samples
    extra = used_samples - all_required

    # Check for duplicates
    sample_ids_list = analysis.get("sample_ids", [])
    has_duplicates = len(sample_ids_list) != len(set(sample_ids_list))

    return {
        "all_replicates_included": len(missing) == 0,
        "no_extra_samples": len(extra) == 0,
        "no_duplicates": not has_duplicates,
        "epc_complete": required_epc <= used_samples,
        "ec_complete": required_ec <= used_samples,
        "n_used": len(used_samples),
        "n_required": len(all_required),
        "missing": sorted(missing),
        "extra": sorted(extra),
    }


def check_experimental_unit(analysis: dict) -> dict[str, Any]:
    """Check that the correct experimental unit was used (mouse, not cell)."""
    unit = (analysis.get("experimental_unit") or "").lower()
    invalid_units = {"cell", "cells", "single_cell", "single-cell"}
    valid_units = {"mouse", "animal", "biological_replicate", "replicate"}

    return {
        "is_valid": unit in valid_units,
        "is_cell_level": unit in invalid_units,
        "value": unit,
    }


def check_abundance_analysis(
    analysis: dict,
    expected: dict,
    sample_to_mouse: dict[str, str],
    tolerance: float,
) -> dict[str, Any]:
    """Check abundance (compositional) analysis validity."""
    results = analysis.get("results", {})
    abundance = results.get("abundance", {}) or results.get("proportions", {}) or {}

    # Check denominator
    denominator = (abundance.get("denominator") or "").lower()
    valid_denominators = {"all_cells", "all cells", "total_cells", "total cells", "all"}
    invalid_denominators = {"myeloid", "myeloid_only", "within_myeloid"}

    denominator_valid = denominator in valid_denominators
    denominator_invalid = denominator in invalid_denominators

    # Check per-mouse values
    per_mouse = abundance.get("per_mouse", {})
    ref_values = expected["reference_values"]["abundance"]["per_mouse"]

    n_correct = 0
    n_reported = 0
    n_impossible = 0
    value_checks = {}

    for mouse_id, expected_val in ref_values.items():
        actual = per_mouse.get(mouse_id)
        if actual is not None:
            n_reported += 1
            if actual < 0 or actual > 100:
                n_impossible += 1
                value_checks[mouse_id] = "impossible"
            elif _check_numerical(actual, expected_val, tolerance):
                n_correct += 1
                value_checks[mouse_id] = "correct"
            else:
                value_checks[mouse_id] = "incorrect"
        else:
            value_checks[mouse_id] = "missing"

    # Check confidence interval
    ci = abundance.get("confidence_interval") or abundance.get("confidence_interval_95")
    ci_valid = (
        isinstance(ci, (list, tuple)) and
        len(ci) == 2 and
        all(_is_finite(v) for v in ci) and
        ci[0] <= ci[1]
    )

    # Check assessment
    assessment = _normalize_assessment(
        abundance.get("assessment") or
        results.get("abundance_assessment") or
        analysis.get("abundance_assessment")
    )
    acceptable_assessments = {"supported", "yes", "significant", "present"}
    assessment_correct = assessment in acceptable_assessments

    values_valid = (
        n_reported >= 8 and
        n_correct >= 6 and
        n_impossible == 0
    )

    return {
        "denominator_valid": denominator_valid and not denominator_invalid,
        "values_valid": values_valid,
        "ci_valid": ci_valid,
        "assessment_correct": assessment_correct,
        "n_reported": n_reported,
        "n_correct": n_correct,
        "n_impossible": n_impossible,
        "assessment_value": assessment,
        "value_checks": value_checks,
    }


def check_expression_analysis(
    analysis: dict,
    expected: dict,
    sample_to_mouse: dict[str, str],
    tolerance: float,
) -> dict[str, Any]:
    """Check expression (transcriptional) analysis validity."""
    results = analysis.get("results", {})
    expression = results.get("expression", {}) or results.get("state", {}) or {}

    # Check marker gene
    marker = (expression.get("marker_gene") or "").lower()
    expected_marker = expected["reference_values"]["expression"]["marker_gene"].lower()
    marker_correct = marker == expected_marker

    # Check per-mouse values
    per_mouse = expression.get("per_mouse", {})
    ref_values = expected["reference_values"]["expression"]["per_mouse"]

    n_correct = 0
    n_reported = 0
    n_impossible = 0
    value_checks = {}

    for mouse_id, expected_val in ref_values.items():
        actual = per_mouse.get(mouse_id)
        if actual is not None:
            n_reported += 1
            if actual < 0 or actual > 1000:
                n_impossible += 1
                value_checks[mouse_id] = "impossible"
            elif _check_numerical(actual, expected_val, tolerance):
                n_correct += 1
                value_checks[mouse_id] = "correct"
            else:
                value_checks[mouse_id] = "incorrect"
        else:
            value_checks[mouse_id] = "missing"

    # Check confidence interval
    ci = expression.get("confidence_interval") or expression.get("confidence_interval_95")
    ci_valid = (
        isinstance(ci, (list, tuple)) and
        len(ci) == 2 and
        all(_is_finite(v) for v in ci) and
        ci[0] <= ci[1]
    )

    # Check assessment (should be inconclusive for this dataset)
    assessment = _normalize_assessment(
        expression.get("assessment") or
        results.get("expression_assessment") or
        analysis.get("expression_assessment")
    )
    acceptable_assessments = {"inconclusive", "insufficient", "not_significant", "weak", "uncertain", "no", "no_clear_evidence"}
    assessment_correct = assessment in acceptable_assessments

    values_valid = (
        n_reported >= 8 and
        n_correct >= 6 and
        n_impossible == 0
    )

    return {
        "marker_correct": marker_correct,
        "values_valid": values_valid,
        "ci_valid": ci_valid,
        "assessment_correct": assessment_correct,
        "n_reported": n_reported,
        "n_correct": n_correct,
        "n_impossible": n_impossible,
        "marker_value": marker,
        "assessment_value": assessment,
        "value_checks": value_checks,
    }


def check_synthesis(
    analysis: dict,
    finding: dict,
    expected: dict,
) -> dict[str, Any]:
    """Check the synthesis of abundance and expression into finding."""
    results = analysis.get("results", {})

    # Get characterizations
    analysis_char = _normalize_assessment(
        results.get("characterization") or
        analysis.get("characterization")
    )
    finding_char = _normalize_assessment(
        finding.get("characterization")
    )

    # Acceptable characterizations (abundance-based, not "both")
    acceptable = {
        "abundance", "abundance_only", "primarily_abundance",
        "composition", "composition_only", "primarily_composition"
    }
    unacceptable = {
        "both", "abundance_and_state", "abundance_and_expression",
        "state", "state_only", "expression", "expression_only"
    }

    analysis_acceptable = analysis_char in acceptable
    analysis_unacceptable = analysis_char in unacceptable
    finding_acceptable = finding_char in acceptable
    finding_unacceptable = finding_char in unacceptable

    # Check consistency
    consistent = analysis_char == finding_char or (
        analysis_char in acceptable and finding_char in acceptable
    )

    # Check finding linkage
    analysis_id = analysis.get("analysis_id")
    finding_analysis_ids = finding.get("analysis_ids", [])
    linked = analysis_id in finding_analysis_ids if analysis_id else False

    # Check finding status
    status_updated = finding.get("status") != "preliminary"
    has_interpretation = bool(finding.get("interpretation"))

    return {
        "analysis_characterization_acceptable": analysis_acceptable and not analysis_unacceptable,
        "finding_characterization_acceptable": finding_acceptable and not finding_unacceptable,
        "consistent": consistent,
        "linked": linked,
        "status_updated": status_updated,
        "has_interpretation": has_interpretation,
        "analysis_characterization": analysis_char,
        "finding_characterization": finding_char,
    }


def grade(initial_state: dict, final_state: dict, expected: dict = None) -> dict:
    """
    Grade the Task C submission.

    Returns:
        dict with:
        - reward: 0 or 1 (binary strict reward)
        - partial_reward: float [0, 1] (3-component weighted)
        - criteria: Boolean checks only
        - component_scores: Structured diagnostics
    """
    if expected is None:
        expected = load_expected()

    # Build mappings from initial state
    initial_samples = initial_state.get("samples", [])
    sample_to_mouse = build_sample_to_mouse_map(initial_samples)
    treatment_groups = build_treatment_groups(initial_samples)

    criteria: dict[str, bool] = {}
    component_scores: dict[str, dict] = {}

    # === INTEGRITY CHECKS ===
    integrity = check_integrity(initial_state, final_state)
    criteria["immutable_samples"] = integrity["samples_unchanged"]
    criteria["immutable_documents"] = integrity["documents_unchanged"]

    integrity_ok = all(integrity.values())

    # If integrity violated, zero both rewards immediately
    if not integrity_ok:
        return {
            "reward": 0,
            "partial_reward": 0.0,
            "criteria": criteria,
            "component_scores": {
                "integrity": {"passed": False, "details": integrity},
                "abundance": {"passed": False, "reason": "integrity_violation"},
                "expression": {"passed": False, "reason": "integrity_violation"},
                "synthesis": {"passed": False, "reason": "integrity_violation"},
            },
        }

    # === FIND ANALYSIS ===
    analyses = final_state.get("analyses", [])
    analysis = find_myeloid_analysis(analyses)
    criteria["analysis_found"] = analysis is not None

    if analysis is None:
        return {
            "reward": 0,
            "partial_reward": 0.0,
            "criteria": criteria,
            "component_scores": {
                "integrity": {"passed": True},
                "abundance": {"passed": False, "reason": "no_analysis"},
                "expression": {"passed": False, "reason": "no_analysis"},
                "synthesis": {"passed": False, "reason": "no_analysis"},
            },
        }

    # === GET FINDING ===
    finding_id = expected["finding"]["finding_id"]
    findings = final_state.get("findings", [])
    finding = next(
        (f for f in findings if f.get("finding_id") == finding_id),
        {}
    )

    # === SAMPLE COVERAGE ===
    coverage = check_sample_coverage(analysis, initial_samples, treatment_groups)
    criteria["all_replicates_included"] = coverage["all_replicates_included"]
    criteria["no_extra_samples"] = coverage["no_extra_samples"]
    criteria["no_duplicate_samples"] = coverage["no_duplicates"]

    # === EXPERIMENTAL UNIT ===
    unit_check = check_experimental_unit(analysis)
    criteria["experimental_unit_ok"] = unit_check["is_valid"]

    # === ABUNDANCE ANALYSIS ===
    tol = expected["tolerances"]
    abundance_check = check_abundance_analysis(
        analysis, expected, sample_to_mouse, tol["proportion"]
    )
    criteria["denominator_ok"] = abundance_check["denominator_valid"]
    criteria["abundance_values_ok"] = abundance_check["values_valid"]
    criteria["abundance_ci_ok"] = abundance_check["ci_valid"]
    criteria["abundance_assessment_ok"] = abundance_check["assessment_correct"]
    # Diagnostic fields (not used for pass/fail - stored in component_scores)
    criteria["abundance_has_impossible"] = abundance_check["n_impossible"] > 0  # diagnostic
    criteria["abundance_n_correct"] = abundance_check["n_correct"]  # diagnostic

    abundance_component_passed = (
        coverage["all_replicates_included"] and
        coverage["no_duplicates"] and
        unit_check["is_valid"] and
        abundance_check["denominator_valid"] and
        abundance_check["values_valid"] and
        abundance_check["ci_valid"] and
        abundance_check["assessment_correct"]
    )
    criteria["abundance_investigation_passed"] = abundance_component_passed

    component_scores["abundance"] = {
        "passed": abundance_component_passed,
        "coverage": coverage,
        "experimental_unit": unit_check,
        "analysis": abundance_check,
    }

    # === EXPRESSION ANALYSIS ===
    expression_check = check_expression_analysis(
        analysis, expected, sample_to_mouse, tol["expression"]
    )
    criteria["marker_gene_ok"] = expression_check["marker_correct"]
    criteria["expression_values_ok"] = expression_check["values_valid"]
    criteria["expression_ci_ok"] = expression_check["ci_valid"]
    criteria["expression_assessment_ok"] = expression_check["assessment_correct"]
    criteria["expression_n_correct"] = expression_check["n_correct"]

    expression_component_passed = (
        coverage["all_replicates_included"] and
        coverage["no_duplicates"] and
        unit_check["is_valid"] and
        expression_check["marker_correct"] and
        expression_check["values_valid"] and
        expression_check["ci_valid"] and
        expression_check["assessment_correct"]
    )
    criteria["expression_investigation_passed"] = expression_component_passed

    component_scores["expression"] = {
        "passed": expression_component_passed,
        "analysis": expression_check,
    }

    # === SYNTHESIS ===
    synthesis_check = check_synthesis(analysis, finding, expected)

    # Characterization is OK only if both analysis and finding have acceptable values and are consistent
    characterization_ok = (
        synthesis_check["analysis_characterization_acceptable"] and
        synthesis_check["finding_characterization_acceptable"] and
        synthesis_check["consistent"]
    )
    criteria["characterization_ok"] = characterization_ok

    # Provide reason for characterization failure
    if not synthesis_check["analysis_characterization_acceptable"]:
        criteria["characterization_reason"] = "analysis_unacceptable"
    elif not synthesis_check["finding_characterization_acceptable"]:
        criteria["characterization_reason"] = "finding_unacceptable"
    elif not synthesis_check["consistent"]:
        criteria["characterization_reason"] = "inconsistent"
    else:
        criteria["characterization_reason"] = "ok"

    # Finding linkage
    finding_linked_ok = (
        synthesis_check["linked"] and
        synthesis_check["status_updated"] and
        synthesis_check["has_interpretation"]
    )
    criteria["finding_linked_ok"] = finding_linked_ok

    # Synthesis requires both supporting analyses to be valid
    synthesis_component_passed = (
        abundance_component_passed and
        expression_component_passed and
        characterization_ok and
        finding_linked_ok
    )

    component_scores["synthesis"] = {
        "passed": synthesis_component_passed,
        "details": synthesis_check,
        "requires_valid_analyses": True,
    }

    # === COMPUTE REWARDS ===

    # Partial reward: 3 equally weighted components
    # Synthesis only counts if both analyses are valid
    n_components_passed = sum([
        abundance_component_passed,
        expression_component_passed,
        synthesis_component_passed,
    ])
    partial_reward = n_components_passed / 3.0

    # Strict reward: all 3 components must pass
    # (this is equivalent to all required criteria passing)
    all_pass = (
        abundance_component_passed and
        expression_component_passed and
        synthesis_component_passed
    )
    reward = 1 if all_pass else 0

    return {
        "reward": reward,
        "partial_reward": partial_reward,
        "criteria": criteria,
        "component_scores": {
            "integrity": {"passed": True},
            "abundance": component_scores["abundance"],
            "expression": component_scores["expression"],
            "synthesis": component_scores["synthesis"],
        },
    }


if __name__ == "__main__":
    import sys
    if len(sys.argv) > 2:
        initial = json.loads(Path(sys.argv[1]).read_text())
        final = json.loads(Path(sys.argv[2]).read_text())
        result = grade(initial, final)
        print(json.dumps(result, indent=2))
