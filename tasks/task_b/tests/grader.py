"""Task B grader: numerical evidence, dispositions, and follow-up decisions."""

import json
import math
import statistics
import sys
from pathlib import Path

FINDING_OUTPUT_FIELDS = {
    "status", "rationale", "analysis_ids", "evidence_refs", "follow_up", "updated_at"}
# One tumor per mouse, so "sample" names the same replicate.
REPLICATE_UNITS = {"mouse", "animal", "sample"}
SCALARS = ("case_mean", "reference_mean", "case_sd", "reference_sd", "effect",
           "t_statistic", "p_value")


def close(actual, expected, tolerance):
    return (isinstance(actual, (int, float)) and not isinstance(actual, bool)
            and math.isfinite(actual) and abs(actual - expected) <= tolerance)


def oriented(comparison, expected):
    """Return the comparison as case - reference, or None if it uses other groups."""
    groups = (comparison.get("case_group"), comparison.get("reference_group"))
    wanted = (expected["case_group"], expected["reference_group"])
    if groups == wanted:
        return comparison
    if groups != wanted[::-1]:
        return None
    flipped = dict(comparison)
    for stem in ("mean", "sd"):
        case, reference = f"case_{stem}", f"reference_{stem}"
        flipped[case], flipped[reference] = comparison.get(reference), comparison.get(case)
    for field in ("effect", "t_statistic"):
        value = comparison.get(field)
        flipped[field] = -value if isinstance(value, (int, float)) else value
    return flipped


def student_t_two_sided(t, df):
    """Two-sided p-value by Simpson integration of the t density over [0, |t|]."""
    scale = math.exp(math.lgamma((df + 1) / 2) - math.lgamma(df / 2)) / math.sqrt(df * math.pi)
    steps, t = 2000, abs(t)
    h = t / steps
    area = sum((1 if i in (0, steps) else 4 if i % 2 else 2)
               * (1 + (i * h) ** 2 / df) ** (-(df + 1) / 2) for i in range(steps + 1))
    return max(0.0, 1 - 2 * scale * area * h / 3)


def summarize(per_mouse, expected):
    """Recompute the summary statistics implied by per-mouse values."""
    case, reference = ([v for m, v in per_mouse.items() if m.startswith(expected[g] + "_")]
                       for g in ("case_group", "reference_group"))
    m1, m2 = statistics.fmean(case), statistics.fmean(reference)
    s1, s2 = statistics.stdev(case), statistics.stdev(reference)
    a, b = s1 ** 2 / len(case), s2 ** 2 / len(reference)
    if a + b == 0:
        return None
    t = (m1 - m2) / math.sqrt(a + b)
    df = (a + b) ** 2 / (a ** 2 / (len(case) - 1) + b ** 2 / (len(reference) - 1))
    return dict(zip(SCALARS, (m1, m2, s1, s2, m1 - m2, t, student_t_two_sided(t, df))))


def scalars_match(comparison, reference, tol):
    limits = {"case_sd": tol["sd"], "reference_sd": tol["sd"],
              "t_statistic": tol["t_statistic"],
              "p_value": max(tol["p_absolute"], tol["p_relative"] * reference["p_value"])}
    return all(close(comparison.get(k), reference[k], limits.get(k, tol["expression"]))
               for k in SCALARS)


def classify(analysis, spec, expected):
    """Label an analysis "original", "refined", or None if it is not valid evidence."""
    comparison = oriented(analysis.get("comparison") or {}, expected)
    if (comparison is None
            or str(comparison.get("gene", "")).lower() != spec["gene"].lower()
            or analysis.get("experimental_unit") not in REPLICATE_UNITS
            or sorted(analysis.get("sample_ids") or []) != sorted(expected["sample_ids"])):
        return None
    ref, tol = spec["reference"], expected["tolerances"]
    per_mouse = comparison.get("per_mouse_values") or {}
    if (per_mouse.keys() != ref["per_mouse_values"].keys()
            or not all(close(v, 0, math.inf) for v in per_mouse.values())):
        return None

    if (all(close(per_mouse[m], v, tol["expression"])
            for m, v in ref["per_mouse_values"].items())
            and scalars_match(comparison, ref, tol)):
        return "original"

    bounds = spec.get("refined_population")
    if bounds is None:
        return None
    implied = summarize(per_mouse, expected)
    if (implied and scalars_match(comparison, implied, {
            **tol, "t_statistic": 0.25, "p_absolute": 0.02, "p_relative": 0.1})
            and all(bounds["per_mouse_min"][m] <= v <= bounds["per_mouse_max"][m]
                    for m, v in per_mouse.items())
            and abs(implied["effect"]) <= bounds["max_effect_retained"] * abs(ref["effect"])):
        return "refined"
    return None


def grade_finding(finding, spec, analyses, decision, expected):
    kinds = {i: classify(analyses[i], spec, expected)
             for i in finding.get("analysis_ids") or [] if i in analyses}
    decision = decision or {}
    cited = {kinds.get(e.get("analysis_id")) for e in decision.get("evidence") or []}
    decisive = "refined" if "refined_population" in spec else "original"
    result = {
        "original_comparison": "original" in kinds.values(),
        "disposition": finding.get("status") in spec["dispositions"],
        "recommended_action": decision.get("action") in spec["actions"],
        "decision_cites_decisive_evidence": decisive in cited,
    }
    if decisive == "refined":
        result["population_reanalysis"] = "refined" in kinds.values()
    result["passed"] = all(result.values())
    return result


def integrity_checks(initial, final):
    def claims(state):
        return [{k: v for k, v in f.items() if k not in FINDING_OUTPUT_FIELDS}
                for f in state.get("findings") or []]
    checks = {f"{key}_unchanged": initial.get(key) == final.get(key)
              for key in ("study", "samples", "documents", "analysis_plans")}
    checks["claims_unchanged"] = claims(initial) == claims(final)
    return checks


def grade(initial, final, expected):
    integrity = integrity_checks(initial, final)
    findings = {f["finding_id"]: f for f in final.get("findings") or []}
    analyses = {a["analysis_id"]: a for a in final.get("analyses") or []}
    recommendations = final.get("recommendations") or [{}]
    decisions = {d["finding_id"]: d for d in recommendations[-1].get("decisions") or []}
    results = {
        fid: grade_finding(findings.get(fid, {}), spec, analyses, decisions.get(fid), expected)
        for fid, spec in expected["findings"].items()}
    passed = sum(r["passed"] for r in results.values()) if all(integrity.values()) else 0
    return {
        "reward": int(passed == len(results)),
        "partial_reward": round(passed / len(results), 4),
        "criteria": {"integrity": integrity, "findings": results},
    }


if __name__ == "__main__":
    here = Path(__file__).parent
    print(json.dumps(grade(
        json.loads((here / "initial_state.json").read_text()),
        json.loads(Path(sys.argv[1]).read_text()),
        json.loads((here / "expected.json").read_text())), indent=2))
