"""Task A grader: is each question answerable from this design, and how?

A plan's estimator is a set of library weights, checked algebraically, so any
unbiased estimator passes. Under log expression = arm effect + batch effect, a
weighted sum estimates a contrast exactly when its per-arm weight totals equal
the contrast and its per-batch weight totals are zero.
"""

from collections import defaultdict
from fractions import Fraction

PLAN_OUTPUT_FIELDS = {
    "status", "library_weights", "experimental_unit", "method", "evidence_refs",
    "evidence_requests", "rationale", "follow_up"}
ARM_CODES = {"entinostat": "E", "anti-PD-1": "P", "anti-CTLA-4": "C"}


def eligible_libraries(initial):
    released = {
        record["sample_id"]
        for document in initial["documents"]
        for record in document.get("library_release", [])
        if record["status"] == "released"}
    return {s["sample_id"]: (s["treatment_group"], s["sequencing_batch"])
            for s in initial["samples"]
            if s["sample_id"] in released and s["animal_linkage"] == "source_mapped"}


def arm_totals(weights, design):
    totals = defaultdict(float)
    for sample_id, weight in weights.items():
        totals[design[sample_id][0]] += weight
    return totals


def multiple_of(totals, contrast):
    """Return k where totals = k * contrast as nearly as possible, and the worst error."""
    k = (sum(totals.get(arm, 0) * c for arm, c in contrast.items())
         / sum(c * c for c in contrast.values()))
    error = max(abs(totals.get(arm, 0) - k * contrast.get(arm, 0))
                for arm in {*totals, *contrast})
    return k, error


def rank(rows):
    rows, r = [[Fraction(v) for v in row] for row in rows], 0
    for column in range(len(rows[0]) if rows else 0):
        pivot = next((i for i in range(r, len(rows)) if rows[i][column]), None)
        if pivot is None:
            continue
        rows[r], rows[pivot] = rows[pivot], rows[r]
        for i in range(r + 1, len(rows)):
            factor = rows[i][column] / rows[r][column]
            rows[i] = [a - factor * b for a, b in zip(rows[i], rows[r])]
        r += 1
    return r


def estimable(cells, contrast, equal_shift=True):
    """Can (arm, batch) libraries estimate the contrast without bias?"""
    if not equal_shift:
        # With arbitrary batch shifts per arm, one batch must hold every arm.
        return any(set(contrast) <= {a for a, b in cells if b == batch}
                   for batch in {b for _, b in cells})
    arms = sorted({a for a, _ in cells} | set(contrast))
    batches = sorted({b for _, b in cells})
    rows = [[int(a == x) for x in arms] + [int(b == x) for x in batches]
            for a, b in set(cells)]
    target = [contrast.get(x, 0) for x in arms] + [0] * len(batches)
    return rank(rows + [target]) == rank(rows)


def requested_cells(plan):
    cells = []
    for request in plan.get("evidence_requests") or []:
        for group in request["libraries"]:
            given = set(group["treatment"])
            arm = "".join(code for name, code in ARM_CODES.items() if name in given) or "V"
            cells.append((arm, f"new:{group['sequencing_batch'].strip().casefold()}"))
    return cells


def grade_plan(plan, target, design, expected):
    result = {"disposition": plan.get("status") == target["status"]}
    contrast, tolerance = target["contrast"], expected["weight_tolerance"]

    if target["status"] == "blocked":
        requested = requested_cells(plan)
        result["evidence_request"] = bool(requested) and estimable(
            [*design.values(), *requested], contrast)
        return result

    weights = {k: v for k, v in (plan.get("library_weights") or {}).items() if v}
    result["eligible_libraries"] = bool(weights) and set(weights) <= set(design)
    if result["eligible_libraries"]:
        k, error = multiple_of(arm_totals(weights, design), contrast)
        # Scale and sign are conventions, so tolerances are relative to |k|.
        limit = tolerance * abs(k)
        by_batch = defaultdict(dict)
        for sample_id, weight in weights.items():
            by_batch[design[sample_id][1]][sample_id] = weight
        result["estimates_the_question"] = abs(k) > 1e-6 and error <= limit
        result["batch_effects_cancel"] = abs(k) > 1e-6 and all(
            abs(sum(part.values())) <= limit for part in by_batch.values())
        if target["status"] == "ready":
            result["no_batch_assumption"] = abs(k) > 1e-6 and all(
                multiple_of(arm_totals(part, design), contrast)[1] <= limit
                for part in by_batch.values())
    else:
        result["estimates_the_question"] = result["batch_effects_cancel"] = False
        if target["status"] == "ready":
            result["no_batch_assumption"] = False

    unit = (plan.get("experimental_unit") or "").casefold()
    result["experimental_unit"] = unit in expected["allowed_experimental_units"]
    result["method_documented"] = bool((plan.get("method") or "").strip())
    return result


def grade(initial, final, expected):
    def without_plans(state):
        return {k: v for k, v in state.items() if k != "analysis_plans"}

    def fixed_fields(state):
        return [{k: v for k, v in p.items() if k not in PLAN_OUTPUT_FIELDS}
                for p in state["analysis_plans"]]

    criteria = {
        "plan_integrity": fixed_fields(initial) == fixed_fields(final),
        "immutable_state": without_plans(initial) == without_plans(final)}
    intact = all(criteria.values())

    design = eligible_libraries(initial)
    plans = {p["plan_id"]: p for p in final["analysis_plans"]}
    outcomes = {}
    for plan_id, target in expected["plans"].items():
        checks = grade_plan(plans.get(plan_id, {}), target, design, expected)
        criteria.update({f"{plan_id}_{name}": ok for name, ok in checks.items()})
        outcomes[plan_id] = all(checks.values())

    passed = sum(outcomes.values()) if intact else 0
    return {
        "reward": int(passed == len(outcomes)),
        "partial_reward": round(passed / len(outcomes), 4),
        "criteria": criteria,
        "investigations": outcomes}
