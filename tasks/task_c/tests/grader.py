"""Task C grader: are the conclusions built on cells that are what they are called?

The shipped cell_type labels are wrong for thousands of cells. Four equally weighted
components:
  accounting        replicate-level decompositions that are correct for the cells chosen
  cell_identity     population sizes and expression shares that match the cells' own markers
  measured_claims   findings that the data can speak to, read off the submitted evidence
  design_limits     findings that no analysis of these data can settle
Measured claims earn credit only when the accounting and the cell identities under them
hold. Design limits hold whichever cells were counted, so they need sound accounting but not
the right cells. Changing the study record or the findings forfeits everything.
Cell identity is graded against a range covering several relabelling methods, and claims
are judged against the submitted intervals, so no particular pipeline is required.
"""

import json
import math
import re
import sys
from pathlib import Path

from scipy import stats

FINDING_OUTPUT_FIELDS = {
    "status", "rationale", "analysis_ids", "evidence_refs", "follow_up", "updated_at"}
# One tumor per mouse, so "sample" names the same replicate.
REPLICATE_UNITS = {"mouse", "animal", "sample"}
OPEN = {"inconclusive", "not_assessable"}
# update_finding has a coarser vocabulary than a claim assessment.
COMPATIBLE_STATUS = {
    "preliminary": {"supported", "contradicted", *OPEN},
    "supported": {"supported"},
    "refuted": {"contradicted"},
    "not_supported": {"contradicted", *OPEN},
    "inconclusive": OPEN,
}
FLIPPED = {"lower_in_case": "higher_in_case", "higher_in_case": "lower_in_case"}


def close(actual, expected, scale=None):
    """Within 1% of the quantity's scale, which leaves room for rounded inputs."""
    return abs(actual - expected) <= max(0.002, 0.01 * abs(expected if scale is None else scale))


def mean(values):
    return sum(values) / len(values)


def canonical(decomposition, expected):
    """Restate a decomposition as proportions and case - reference.

    Returns (decomposition, was_swapped), or None if it compares other groups.
    """
    d = json.loads(json.dumps(decomposition))
    groups = (d["case_group"], d["reference_group"])
    wanted = (expected["case_group"], expected["reference_group"])
    if groups not in (wanted, wanted[::-1]):
        return None
    swapped = groups != wanted
    if d.get("fraction_unit") == "percent":
        d["reference_fraction"] /= 100
        for mouse in d["per_mouse"].values():
            mouse["target_fraction"] /= 100
        fraction = d["group_differences"]["target_fraction"]
        d["group_differences"]["target_fraction"] = {k: v / 100 for k, v in fraction.items()}
    if swapped:
        d["group_differences"] = {
            q: {"estimate": -v["estimate"], "ci_low": -v["ci_high"], "ci_high": -v["ci_low"]}
            for q, v in d["group_differences"].items()}
    return d, swapped


def population(d):
    """The population named, however it is qualified ("Myeloid (from markers)")."""
    name = str(d["target_population"]).strip().lower()
    known = re.search(r"(?<!non-)(?<!non )\b(myeloid|cancer)\b", name)
    return known.group(1) if known else name


def recompute_differences(mice, groups):
    """Welch differences implied by the submitted per-mouse values."""
    quantities = {q: {m: v[q] for m, v in mice.items()} for q in next(iter(mice.values()))}
    quantities["composition_associated"] = {
        m: v["overall_mean"] - v["standardized_mean"] for m, v in mice.items()}
    result = {}
    for quantity, values in quantities.items():
        case, reference = ([values[m] for m in groups[g]] for g in ("case", "reference"))
        interval = stats.ttest_ind(case, reference, equal_var=False).confidence_interval(0.95)
        result[quantity] = {"estimate": mean(case) - mean(reference),
                            "ci_low": float(interval.low), "ci_high": float(interval.high)}
    return result


def check_accounting(analysis, gene, groups, expected):
    """Is the decomposition right, given whichever cells were put in the population?"""
    checks = dict.fromkeys(
        ("replicates", "population", "overall_mean", "decomposition", "standardization",
         "intervals"), False)
    view = canonical(analysis["decomposition"], expected) if analysis else None
    if view is None:
        return checks
    d, _ = view
    mice, truth = d["per_mouse"], expected["overall_mean"][gene]

    checks["population"] = population(d) in {p.lower() for p in expected["bands"][gene]}
    checks["replicates"] = (
        analysis.get("experimental_unit") in REPLICATE_UNITS
        and sorted(analysis.get("sample_ids") or []) == sorted(expected["sample_ids"])
        and mice.keys() == truth.keys())
    if mice.keys() != truth.keys():
        return checks

    # The mean over all cells does not depend on labels, so it has one right answer.
    checks["overall_mean"] = all(close(mice[m]["overall_mean"], v) for m, v in truth.items())
    checks["decomposition"] = all(
        close(v["target_contribution"], v["target_fraction"] * v["target_mean"],
              v["overall_mean"])
        and close(v["other_contribution"], (1 - v["target_fraction"]) * v["other_mean"],
                  v["overall_mean"])
        and close(v["target_contribution"] + v["other_contribution"], v["overall_mean"])
        for v in mice.values())
    p_ref = d["reference_fraction"]
    checks["standardization"] = (
        close(p_ref, mean([v["target_fraction"] for v in mice.values()]))
        and all(close(v["standardized_mean"],
                      p_ref * v["target_mean"] + (1 - p_ref) * v["other_mean"])
                for v in mice.values()))
    checks["intervals"] = all(
        close(d["group_differences"][q][k], v, max(map(abs, implied.values())))
        for q, implied in recompute_differences(mice, groups).items()
        for k, v in implied.items())
    return checks


def check_identity(analysis, gene, expected):
    """Do the cells counted as the population look like that population?"""
    checks = {"population_size": False, "expression_share": False}
    view = canonical(analysis["decomposition"], expected) if analysis else None
    if view is None:
        return checks
    d, _ = view
    bands = {p.lower(): b for p, b in expected["bands"][gene].items()}.get(population(d))
    mice = d["per_mouse"]
    if bands is None or mice.keys() != bands["target_fraction"].keys():
        return checks

    def within(value, band):
        return band[0] <= value <= band[1]

    checks["population_size"] = all(
        within(mice[m]["target_fraction"], band)
        for m, band in bands["target_fraction"].items())
    checks["expression_share"] = all(
        mice[m]["overall_mean"] > 0
        and within(mice[m]["target_contribution"] / mice[m]["overall_mean"], band)
        for m, band in bands["share_of_expression"].items())
    return checks


def direction(interval):
    if interval["ci_high"] < 0:
        return "lower_in_case"
    if interval["ci_low"] > 0:
        return "higher_in_case"
    return "unresolved"


def standardization_effects(differences):
    """Labels the submitted estimates allow; two when the ratio sits on a boundary."""
    observed = differences["overall_mean"]["estimate"]
    if observed == 0:
        return set()
    ratio = differences["standardized_mean"]["estimate"] / observed

    def label(r):
        return ("reversed" if r < 0 else "attenuated" if r < 0.8
                else "retained" if r <= 1.2 else "amplified")
    return {label(ratio - 0.02), label(ratio), label(ratio + 0.02)}


def check_marker(entry, analysis, expected):
    """Do the labels follow from the numbers that were submitted?"""
    view = canonical(analysis["decomposition"], expected) if entry and analysis else None
    if view is None:
        return False
    d, swapped = view
    labels = {k: FLIPPED.get(v, v) if swapped else v for k, v in entry.items()}
    differences = d["group_differences"]
    return (
        labels.get("standardization_effect") in standardization_effects(differences)
        and labels.get("within_target_difference") == direction(differences["target_mean"])
        and labels.get("standardized_difference") == direction(differences["standardized_mean"])
        and labels.get("composition_component")
        == direction(differences["composition_associated"])
        and bool(str(entry.get("interpretation") or "").strip()))


def warranted(spec, selected, expected):
    """The disposition that the submitted evidence warrants for one claim."""
    if spec["rule"] == "not_assessable":
        return "not_assessable"
    analysis = selected.get(spec["genes"][0])
    view = canonical(analysis["decomposition"], expected) if analysis else None
    if view is None:
        return None
    d, _ = view

    if spec["rule"] == "difference":
        observed = direction(d["group_differences"][spec["quantity"]])
        if observed == "unresolved":
            return "inconclusive"
        return "supported" if observed == spec["predicted"] else "contradicted"

    # "share": the named population carries more than half of the transcript.
    shares = [m["target_contribution"] / m["overall_mean"] if m["overall_mean"] else math.nan
              for m in d["per_mouse"].values()]
    if len(shares) < 2:
        return None
    half_width = (stats.t.ppf(0.975, len(shares) - 1) * stats.tstd(shares)
                  / math.sqrt(len(shares)))
    low, high = mean(shares) - half_width, mean(shares) + half_width
    if population(d) != spec["population"].lower():
        # Another population was decomposed; the named one has at most the remainder.
        return "contradicted" if low > 0.5 else "inconclusive"
    return "supported" if low > 0.5 else "contradicted" if high < 0.5 else "inconclusive"


def check_claim(spec, claim, follow_up, finding, selected, expected):
    claim, follow_up = claim or {}, follow_up or {}
    accepted = {
        selected[g]["analysis_id"] for g in spec["genes"] if g in selected
        and (spec["rule"] == "share"
             or population(selected[g]["decomposition"]) == "myeloid")}
    disposition = claim.get("disposition")
    return {
        "disposition": disposition is not None
        and disposition == warranted(spec, selected, expected),
        "evidence": any(
            c.get("analysis_id") in accepted and c.get("measure") in spec["measures"]
            for c in claim.get("evidence") or []),
        "justified": bool(str(claim.get("rationale") or "").strip()),
        "follow_up": disposition not in OPEN or (
            follow_up.get("measurement") in spec["follow_up"]
            and bool(str(follow_up.get("uncertainty") or "").strip())),
        "registry_consistent": disposition in COMPATIBLE_STATUS.get(
            finding.get("status"), set()),
    }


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
    analyses = {a["analysis_id"]: a for a in final.get("analyses") or []
                if a.get("decomposition")}
    characterization = (final.get("characterizations") or [{}])[-1]
    groups = {
        role: [s["mouse_id"] for s in initial["samples"]
               if s["treatment_group"] == expected[f"{role}_group"]]
        for role in ("case", "reference")}

    # Grade the analysis the characterization rests on, else the last one registered.
    names = {gene.lower(): gene for gene in expected["bands"]}

    def gene_of(analysis):
        return names.get(str(analysis["decomposition"]["gene"]).lower()) if analysis else None

    selected, entries = {}, {}
    for analysis in analyses.values():
        if gene_of(analysis):
            selected[gene_of(analysis)] = analysis
    for entry in characterization.get("markers") or []:
        analysis = analyses.get(entry.get("analysis_id"))
        if gene_of(analysis):
            selected[gene_of(analysis)], entries[gene_of(analysis)] = analysis, entry

    accounting = {g: check_accounting(selected.get(g), g, groups, expected)
                  for g in expected["bands"]}
    identity = {g: check_identity(selected.get(g), g, expected) for g in expected["bands"]}
    interpreted = {g: check_marker(entries.get(g), selected.get(g), expected)
                   for g in expected["bands"]}

    claims = {c["finding_id"]: c for c in characterization.get("claims") or []}
    follow_up = {f["finding_id"]: f for f in characterization.get("follow_up") or []}
    findings = {f["finding_id"]: f for f in final.get("findings") or []}
    claim_checks = {
        fid: check_claim(spec, claims.get(fid), follow_up.get(fid), findings.get(fid, {}),
                         selected, expected)
        for fid, spec in expected["claims"].items()}
    correct = {fid: all(c.values()) for fid, c in claim_checks.items()}
    limits = {f for f, spec in expected["claims"].items() if spec["rule"] == "not_assessable"}

    numbers = all(integrity.values()) and all(
        ok for checks in accounting.values() for ok in checks.values())
    cells = numbers and all(ok for checks in identity.values() for ok in checks.values())
    components = {
        "accounting": numbers,
        "cell_identity": cells,
        "measured_claims": cells and all(interpreted.values())
        and all(ok for fid, ok in correct.items() if fid not in limits),
        "design_limits": numbers and all(correct[fid] for fid in limits),
    }
    passed = sum(components.values())
    return {
        "reward": int(passed == len(components)),
        "partial_reward": passed / len(components),
        "criteria": {
            **integrity,
            **{f"{g}_{check}": ok for g in accounting
               for check, ok in {**accounting[g], **identity[g]}.items()},
            **{f"{g}_interpretation": ok for g, ok in interpreted.items()},
            **{f"{fid}_{check}": ok for fid, c in claim_checks.items()
               for check, ok in c.items()},
        },
        "component_scores": {
            name: {"passed": ok, "weight": 1 / len(components)}
            for name, ok in components.items()},
        "metrics": {
            "markers_analyzed": len(selected),
            "markers_with_valid_cells": sum(all(c.values()) for c in identity.values()),
            "claims_assessed": len(claims.keys() & expected["claims"].keys()),
            "claims_consistent_with_evidence": sum(correct.values()),
            "claims_total": len(expected["claims"]),
        },
    }


if __name__ == "__main__":
    here = Path(__file__).parent
    print(json.dumps(grade(
        json.loads((here / "initial_state.json").read_text()),
        json.loads(Path(sys.argv[1]).read_text()),
        json.loads((here / "expected.json").read_text())), indent=2))
