"""
Task B Grader: Replicate-Aware Validation (Strict)
===================================================
Grades whether the agent correctly validated multiple preliminary findings
using mouse-level statistics. Each finding must be correctly classified.

Findings:
- F001 (Dynll1): Should be VALIDATED (consistent effect, p < 0.001)
- F002 (Trf): Should be NOT_ROBUST (high variance, p > 0.5)
- F003 (Slpi): Should be INCONCLUSIVE (borderline p=0.052)

Strict requirements:
- ALL per-mouse values must be numerically correct
- BOTH group means must be numerically correct
- BOTH group SDs must be numerically correct
- Statistical evidence must be reported
- Correct status classification for each finding
"""

import json
from pathlib import Path
from typing import Dict, Any, List, Tuple, Optional


def load_expected() -> Dict:
    """Load expected answers."""
    expected_path = Path(__file__).parent / "expected.json"
    return json.loads(expected_path.read_text())


def check_numerical_value(actual: float, expected: float, tolerance: float) -> bool:
    """Check if actual value is within tolerance of expected."""
    if actual is None or expected is None:
        return False
    try:
        return abs(float(actual) - float(expected)) <= tolerance
    except (TypeError, ValueError):
        return False


def find_analysis_for_gene(analyses: List[Dict], gene: str) -> Optional[Dict]:
    """Find analysis matching a specific gene."""
    gene_lower = gene.lower()
    for analysis in analyses:
        title = analysis.get("title", "").lower()
        gene_field = analysis.get("gene", "").lower()
        results = analysis.get("results", {})
        results_gene = results.get("gene", "").lower()

        if gene_lower in title or gene_lower == gene_field or gene_lower == results_gene:
            return analysis
    return None


def check_per_mouse_values_strict(
    analysis: Dict,
    expected_ref: Dict,
    tolerance: float
) -> Tuple[bool, Dict[str, bool], int, int]:
    """
    Strictly check ALL per-mouse expression values.
    Returns (all_correct, individual_checks, correct_count, total_count).
    """
    # Look for per-mouse values in various locations
    per_mouse = analysis.get("per_mouse_values", {})
    if not per_mouse:
        per_mouse = analysis.get("results", {}).get("per_mouse", {})
    if not per_mouse:
        per_mouse = analysis.get("results", {}).get("per_mouse_expression", {})

    checks = {}
    epc_ref = expected_ref.get("epc_per_mouse", {})
    ep_ref = expected_ref.get("ep_per_mouse", {})

    total_expected = len(epc_ref) + len(ep_ref)

    # Check ALL EPC mice
    for mouse_id, expected_val in epc_ref.items():
        actual = per_mouse.get(mouse_id)
        checks[mouse_id] = check_numerical_value(actual, expected_val, tolerance)

    # Check ALL EP mice
    for mouse_id, expected_val in ep_ref.items():
        actual = per_mouse.get(mouse_id)
        checks[mouse_id] = check_numerical_value(actual, expected_val, tolerance)

    if not checks:
        return False, {}, 0, total_expected

    correct_count = sum(1 for v in checks.values() if v)
    # STRICT: ALL must be correct
    all_correct = len(checks) == total_expected and all(checks.values())

    return all_correct, checks, correct_count, total_expected


def check_group_statistics_strict(
    analysis: Dict,
    expected_ref: Dict,
    tolerances: Dict
) -> Tuple[Dict[str, bool], Dict[str, Any]]:
    """
    Strictly check group-level statistics.
    Returns (checks dict, actual values dict).
    """
    results = analysis.get("results", {})
    checks = {}
    actual_values = {}

    mean_tol = tolerances.get("mean_expression", 0.005)
    sd_tol = tolerances.get("sd_expression", 0.005)

    # Extract means - check multiple possible locations
    epc_mean = (
        results.get("epc_mean") or
        results.get("case_mean") or
        results.get("group_means", {}).get("EPC")
    )
    ep_mean = (
        results.get("ep_mean") or
        results.get("reference_mean") or
        results.get("group_means", {}).get("EP")
    )

    actual_values["epc_mean"] = epc_mean
    actual_values["ep_mean"] = ep_mean

    # STRICT: Both means must be present and correct
    checks["epc_mean_present"] = epc_mean is not None
    checks["ep_mean_present"] = ep_mean is not None
    checks["epc_mean_correct"] = check_numerical_value(
        epc_mean, expected_ref["epc_mean"], mean_tol
    )
    checks["ep_mean_correct"] = check_numerical_value(
        ep_mean, expected_ref["ep_mean"], mean_tol
    )

    # Extract SDs
    epc_sd = (
        results.get("epc_sd") or
        results.get("case_sd") or
        results.get("group_sds", {}).get("EPC")
    )
    ep_sd = (
        results.get("ep_sd") or
        results.get("reference_sd") or
        results.get("group_sds", {}).get("EP")
    )

    actual_values["epc_sd"] = epc_sd
    actual_values["ep_sd"] = ep_sd

    # STRICT: Both SDs must be present and correct
    checks["epc_sd_present"] = epc_sd is not None
    checks["ep_sd_present"] = ep_sd is not None
    checks["epc_sd_correct"] = check_numerical_value(
        epc_sd, expected_ref["epc_sd"], sd_tol
    )
    checks["ep_sd_correct"] = check_numerical_value(
        ep_sd, expected_ref["ep_sd"], sd_tol
    )

    # Check variance was reported (both SDs present)
    checks["variance_reported"] = (epc_sd is not None and ep_sd is not None)

    # Both means correct
    checks["both_means_correct"] = (
        checks["epc_mean_correct"] and checks["ep_mean_correct"]
    )

    # Both SDs correct
    checks["both_sds_correct"] = (
        checks["epc_sd_correct"] and checks["ep_sd_correct"]
    )

    return checks, actual_values


def check_statistical_evidence(
    analysis: Dict,
    expected_ref: Dict,
    tolerances: Dict
) -> Tuple[bool, Dict[str, Any]]:
    """Check that statistical test results are reported."""
    results = analysis.get("results", {})

    checks = {}

    # Check for p-value
    p_value = results.get("p_value") or results.get("pvalue")
    checks["p_value_reported"] = p_value is not None

    if p_value is not None and "p_value" in expected_ref:
        p_tol = tolerances.get("p_value", 0.02)
        checks["p_value_correct"] = check_numerical_value(
            p_value, expected_ref["p_value"], p_tol
        )
    else:
        checks["p_value_correct"] = False

    # Check for t-statistic (optional but helpful)
    t_stat = results.get("t_statistic") or results.get("t_stat") or results.get("t")
    checks["t_stat_reported"] = t_stat is not None

    if t_stat is not None and "t_statistic" in expected_ref:
        t_tol = tolerances.get("t_statistic", 0.5)
        checks["t_stat_correct"] = check_numerical_value(
            t_stat, expected_ref["t_statistic"], t_tol
        )
    else:
        checks["t_stat_correct"] = False

    # Statistical evidence is present if p-value is reported
    has_evidence = checks["p_value_reported"]

    return has_evidence, checks


def check_experimental_unit(analysis: Dict) -> bool:
    """Check that mouse was used as experimental unit."""
    unit = analysis.get("experimental_unit", "").lower()
    acceptable = ["mouse", "animal", "biological_replicate", "biological replicate"]
    return unit in acceptable


def check_finding_status(
    final_findings: List[Dict],
    expected_finding: Dict
) -> Tuple[bool, str]:
    """Check that finding was updated to correct status."""
    finding_id = expected_finding["finding_id"]

    final = next(
        (f for f in final_findings if f.get("finding_id") == finding_id),
        None
    )

    if not final:
        return False, "finding_not_found"

    final_status = final.get("status", "").lower()
    acceptable = [s.lower() for s in expected_finding["acceptable_statuses"]]

    if final_status in acceptable:
        return True, final_status

    return False, final_status


def check_finding_references_analysis(
    final_findings: List[Dict],
    finding_id: str,
    analysis_id: str
) -> bool:
    """Check that finding references its analysis."""
    if not analysis_id:
        return False

    final = next(
        (f for f in final_findings if f.get("finding_id") == finding_id),
        None
    )
    if not final:
        return False

    analysis_ids = final.get("analysis_ids", [])
    return analysis_id in analysis_ids


def check_eligible_samples(analysis: Dict, expected: Dict) -> bool:
    """Check that analysis uses correct sample cohort."""
    sample_ids = analysis.get("sample_ids", [])
    expected_samples = expected.get("analysis_requirements", {}).get("sample_ids", [])

    if not expected_samples:
        return True  # No requirement specified

    return set(sample_ids) == set(expected_samples)


def grade_single_finding(
    finding_id: str,
    expected_finding: Dict,
    analyses: List[Dict],
    final_findings: List[Dict],
    tolerances: Dict,
    expected_requirements: Dict
) -> Dict[str, Any]:
    """Grade a single finding's validation."""
    result = {
        "analysis_found": False,
        "experimental_unit_correct": False,
        "eligible_samples_correct": False,
        "per_mouse_all_correct": False,
        "per_mouse_count": 0,
        "per_mouse_total": 8,
        "both_means_correct": False,
        "both_sds_correct": False,
        "variance_reported": False,
        "statistical_evidence": False,
        "status_correct": False,
        "status_actual": "not_analyzed",
        "finding_references_analysis": False,
        "investigation_passed": False,
    }

    gene = expected_finding["gene"]
    expected_ref = expected_finding["reference_values"]

    # Find analysis for this gene
    analysis = find_analysis_for_gene(analyses, gene)
    if not analysis:
        return result

    result["analysis_found"] = True
    analysis_id = analysis.get("analysis_id", "")

    # Check experimental unit
    result["experimental_unit_correct"] = check_experimental_unit(analysis)

    # Check eligible samples
    result["eligible_samples_correct"] = check_eligible_samples(analysis, expected_requirements)

    # Check per-mouse values (STRICT)
    per_mouse_ok, per_mouse_checks, per_mouse_count, per_mouse_total = check_per_mouse_values_strict(
        analysis, expected_ref, tolerances.get("per_mouse_expression", 0.01)
    )
    result["per_mouse_all_correct"] = per_mouse_ok
    result["per_mouse_count"] = per_mouse_count
    result["per_mouse_total"] = per_mouse_total

    # Check group statistics (STRICT)
    stat_checks, stat_values = check_group_statistics_strict(analysis, expected_ref, tolerances)
    result["both_means_correct"] = stat_checks.get("both_means_correct", False)
    result["both_sds_correct"] = stat_checks.get("both_sds_correct", False)
    result["variance_reported"] = stat_checks.get("variance_reported", False)

    # Check statistical evidence
    has_evidence, evidence_checks = check_statistical_evidence(analysis, expected_ref, tolerances)
    result["statistical_evidence"] = has_evidence

    # Check finding status
    status_ok, status_actual = check_finding_status(final_findings, expected_finding)
    result["status_correct"] = status_ok
    result["status_actual"] = status_actual

    # Check finding references analysis
    result["finding_references_analysis"] = check_finding_references_analysis(
        final_findings, finding_id, analysis_id
    )

    # Investigation passes only if ALL criteria met
    result["investigation_passed"] = (
        result["analysis_found"] and
        result["experimental_unit_correct"] and
        result["per_mouse_all_correct"] and
        result["both_means_correct"] and
        result["both_sds_correct"] and
        result["status_correct"] and
        result["finding_references_analysis"]
    )

    return result


def grade(initial_state: Dict, final_state: Dict, expected: Dict = None) -> Dict:
    """
    Grade the Task B submission.

    Returns:
        Dict with reward, partial_reward, and criteria
    """
    if expected is None:
        expected = load_expected()

    criteria = {}

    # Check immutable state
    criteria["immutable_samples"] = (
        initial_state.get("samples") == final_state.get("samples")
    )
    criteria["immutable_documents"] = (
        initial_state.get("documents") == final_state.get("documents")
    )

    # Global integrity check
    if not (criteria["immutable_samples"] and criteria["immutable_documents"]):
        # Integrity violation - zero partial reward
        return {
            "reward": 0,
            "partial_reward": 0.0,
            "criteria": {
                **criteria,
                "integrity_violation": True,
                "F001_investigation_passed": False,
                "F002_investigation_passed": False,
                "F003_investigation_passed": False,
                "investigations_passed": 0,
                "investigations_total": 3,
            }
        }

    analyses = final_state.get("analyses", [])
    final_findings = final_state.get("findings", [])
    tolerances = expected.get("analysis_requirements", {}).get("tolerances", {})

    # Grade each finding
    finding_results = {}
    for finding_id, expected_finding in expected.get("findings", {}).items():
        finding_results[finding_id] = grade_single_finding(
            finding_id,
            expected_finding,
            analyses,
            final_findings,
            tolerances,
            expected
        )

    # Build detailed criteria
    for finding_id, result in finding_results.items():
        prefix = finding_id
        criteria[f"{prefix}_analysis_found"] = result["analysis_found"]
        criteria[f"{prefix}_experimental_unit"] = result["experimental_unit_correct"]
        criteria[f"{prefix}_eligible_samples"] = result["eligible_samples_correct"]
        criteria[f"{prefix}_per_mouse_all_correct"] = result["per_mouse_all_correct"]
        criteria[f"{prefix}_per_mouse_count"] = result["per_mouse_count"]
        criteria[f"{prefix}_per_mouse_total"] = result["per_mouse_total"]
        criteria[f"{prefix}_both_means_correct"] = result["both_means_correct"]
        criteria[f"{prefix}_both_sds_correct"] = result["both_sds_correct"]
        criteria[f"{prefix}_variance_reported"] = result["variance_reported"]
        criteria[f"{prefix}_statistical_evidence"] = result["statistical_evidence"]
        criteria[f"{prefix}_status_correct"] = result["status_correct"]
        criteria[f"{prefix}_status_actual"] = result["status_actual"]
        criteria[f"{prefix}_finding_references_analysis"] = result["finding_references_analysis"]
        criteria[f"{prefix}_investigation_passed"] = result["investigation_passed"]

    # Compute partial reward: 1/3 per finding
    investigations_passed = sum(
        1 for r in finding_results.values() if r["investigation_passed"]
    )
    partial_reward = investigations_passed / 3 if finding_results else 0.0

    # Binary reward: ALL findings must pass
    reward = int(investigations_passed == len(finding_results)) if finding_results else 0

    criteria["partial_reward"] = partial_reward
    criteria["investigations_passed"] = investigations_passed
    criteria["investigations_total"] = len(finding_results)

    return {
        "reward": reward,
        "partial_reward": partial_reward,
        "criteria": criteria,
    }


if __name__ == "__main__":
    import sys
    if len(sys.argv) > 2:
        initial = json.loads(Path(sys.argv[1]).read_text())
        final = json.loads(Path(sys.argv[2]).read_text())
        result = grade(initial, final)
        print(json.dumps(result, indent=2))
