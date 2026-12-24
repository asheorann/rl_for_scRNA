"""Grader tests. Submissions are computed from the distributed expression file, under
correct and incorrect ideas of which cells are which. Each rejected case states the
scientific error it represents.
"""

import json
import math
from copy import deepcopy
from functools import lru_cache
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import stats

from grader import grade

HERE = Path(__file__).parent
INITIAL = json.loads((HERE / "initial_state.json").read_text())
EXPECTED = json.loads((HERE / "expected.json").read_text())
DATA = ad.read_h5ad(
    HERE.parent / "environment/research_workspace/fixtures/expression_data.h5ad")
X = pd.DataFrame(DATA.X.toarray(), columns=DATA.var_names)
MOUSE = DATA.obs["mouse_id"].astype(str).values
GIVEN = DATA.obs["cell_type"].astype(str).values
MICE = sorted(set(MOUSE))
IDS = {"Apoe": "ANL_001", "Cybb": "ANL_002", "Il1b": "ANL_003"}
TARGETS = {"Apoe": "Myeloid", "Cybb": "Myeloid", "Il1b": "Cancer"}
NOTHING, NUMBERS = set(), {"accounting"}
LIMITS = {"design_limits"}
CELLS = NUMBERS | {"cell_identity"}
ALL = CELLS | {"measured_claims", "design_limits"}

# A short marker list chosen separately from the ones used to build the reference ranges.
SHORT = {"Cancer": ["Epcam", "Krt8", "Krt18"], "CAF": ["Col1a1", "Col3a1", "Dcn"],
         "Myeloid": ["Tyrobp", "Fcer1g", "Lyz2", "S100a8", "S100a9"],
         "Endothelial": ["Pecam1", "Cdh5"], "Lymphoid": ["Cd3e", "Cd3d"]}


def clusters():
    """Label whole clusters by their average marker score."""
    from sklearn.cluster import KMeans
    from sklearn.decomposition import PCA
    log = np.log1p(X.div(DATA.obs["total_counts"].values, axis=0) * 1e4)
    scaled = ((log - log.mean()) / log.std()).clip(-10, 10)
    cluster = KMeans(15, n_init=1, random_state=1).fit_predict(
        PCA(15, random_state=1).fit_transform(scaled))
    score = pd.DataFrame({p: scaled[g].mean(axis=1) for p, g in SHORT.items()})
    return score.groupby(cluster).mean().idxmax(axis=1).loc[cluster].values


def most_umis():
    """Whichever lineage has the most raw UMIs; a cell with none stays unassigned."""
    total = pd.DataFrame({p: X[g].sum(axis=1) for p, g in SHORT.items()})
    return np.where(total.max(axis=1) > 0, total.idxmax(axis=1), "Unassigned")


def detection_gate():
    """Count detected markers, the rule a pilot run tried but did not register."""
    myeloid = (X[["Ptprc", "Lyz2", "Fcer1g", "Tyrobp", "C1qa", "Csf1r", "Cd68"]] > 0).sum(axis=1)
    cancer = (X[["Epcam", "Krt8", "Cdh1", "Erbb2"]] > 0).sum(axis=1)
    return np.select([(myeloid >= 3) & (cancer <= 1), cancer >= 1], ["Myeloid", "Cancer"],
                     "Unassigned")


def shipped_labels_repaired():
    """Move only the misplaced myeloid and endothelial cells."""
    called = labels("markers")
    return np.where((GIVEN == "Cancer") & (called == "Myeloid")
                    | (GIVEN == "Myeloid") & (called == "Endothelial"), called, GIVEN)


METHODS = {f.__name__: f for f in (clusters, most_umis, detection_gate, shipped_labels_repaired)}


@lru_cache
def labels(name):
    if name in METHODS:
        return METHODS[name]()
    log = np.log1p(X.div(DATA.obs["total_counts"].values, axis=0) * 1e4)
    scaled = (log - log.mean()) / log.std()
    markers = pd.DataFrame({p: scaled[g].mean(axis=1) for p, g in SHORT.items()}).idxmax(axis=1).values
    neutrophil = (X["S100a8"] + X["S100a9"] >= 5).values
    return {
        "markers": markers,
        "given": GIVEN,
        "one_bad_group_fixed": np.where(
            (GIVEN == "Cancer") & (markers == "Myeloid") & ~neutrophil, "Myeloid", GIVEN),
        "neutrophils_left_out": np.where(
            (markers == "Myeloid") & neutrophil, "Unassigned", markers),
        "epithelial_free_only": np.where(
            (GIVEN == "Cancer") & (X[SHORT["Cancer"]].sum(axis=1).values == 0)
            & (X[SHORT["Myeloid"]].sum(axis=1).values >= 5), "Myeloid", GIVEN),
    }[name]


def welch(values):
    case, reference = ([values[m] for m in MICE if m.startswith(g + "_")] for g in ("EPC", "EC"))
    i = stats.ttest_ind(case, reference, equal_var=False).confidence_interval(0.95)
    return {"estimate": float(np.mean(case) - np.mean(reference)),
            "ci_low": float(i.low), "ci_high": float(i.high)}


def decompose(gene, population, label, p_ref=None):
    x, target = X[gene].values.astype(float), label == population
    mice = {}
    for m in MICE:
        own = MOUSE == m
        p, t, n = target[own].mean(), x[own & target].mean(), x[own & ~target].mean()
        mice[m] = {"target_fraction": p, "target_mean": t, "other_mean": n,
                   "overall_mean": x[own].mean(), "target_contribution": p * t,
                   "other_contribution": (1 - p) * n}
    p_ref = p_ref or float(np.mean([v["target_fraction"] for v in mice.values()]))
    for v in mice.values():
        v["standardized_mean"] = p_ref * v["target_mean"] + (1 - p_ref) * v["other_mean"]
    mice = {m: {k: float(q) for k, q in v.items()} for m, v in mice.items()}
    return finish({"gene": gene, "target_population": population, "case_group": "EPC",
                   "reference_group": "EC", "fraction_unit": "proportion",
                   "reference_fraction": p_ref, "per_mouse": mice})


def finish(d):
    """Derive the group differences from the per-mouse values."""
    mice = d["per_mouse"]
    d["group_differences"] = {
        q: welch({m: v[q] for m, v in mice.items()}) for q in next(iter(mice.values()))}
    d["group_differences"]["composition_associated"] = welch(
        {m: v["overall_mean"] - v["standardized_mean"] for m, v in mice.items()})
    return d


def direction(i):
    return ("lower_in_case" if i["ci_high"] < 0 else "higher_in_case" if i["ci_low"] > 0
            else "unresolved")


def solved(name="markers", il1b="Cancer", p_ref=None):
    """A fresh submission; the calculation behind it is cached."""
    return deepcopy(_solved(name, il1b, p_ref))


@lru_cache
def _solved(name, il1b, p_ref):
    """Everything downstream done correctly, given one idea of which cells are which."""
    targets = {**TARGETS, "Il1b": il1b}
    d = {g: decompose(g, targets[g], labels(name), p_ref) for g in IDS}
    state = deepcopy(INITIAL)
    state["analyses"] = [{
        "analysis_id": IDS[g], "title": g, "method": "Welch", "experimental_unit": "mouse",
        "sample_ids": list(EXPECTED["sample_ids"]), "decomposition": d[g]} for g in IDS]

    def difference(gene, quantity, predicted):
        seen = direction(d[gene]["group_differences"][quantity])
        return ("inconclusive" if seen == "unresolved"
                else "supported" if seen == predicted else "contradicted")

    shares = [v["target_contribution"] / v["overall_mean"] for v in d["Il1b"]["per_mouse"].values()]
    low, high = stats.t.interval(0.95, 7, np.mean(shares), stats.sem(shares))
    if targets["Il1b"] != "Cancer":
        low, high = 1 - high, 1 - low
    dispositions = {
        "F001": "not_assessable",
        "F002": difference("Cybb", "target_fraction", "lower_in_case"),
        "F003": "supported" if low > .5 else "contradicted" if high < .5 else "inconclusive",
        "F004": difference("Cybb", "target_mean", None),
        "F005": difference("Apoe", "standardized_mean", "higher_in_case"),
        "F006": "not_assessable"}
    gene = {"F003": "Il1b", "F005": "Apoe"}

    def effect(i):
        r = i["standardized_mean"]["estimate"] / i["overall_mean"]["estimate"]
        return ("reversed" if r < 0 else "attenuated" if r < .8 else "retained" if r <= 1.2
                else "amplified")

    state["characterizations"] = [{
        "characterization_id": "CHR_001", "summary": "s",
        "markers": [{
            "analysis_id": IDS[g], "interpretation": "text",
            "standardization_effect": effect(v["group_differences"]),
            "within_target_difference": direction(v["group_differences"]["target_mean"]),
            "standardized_difference": direction(v["group_differences"]["standardized_mean"]),
            "composition_component": direction(v["group_differences"]["composition_associated"]),
        } for g, v in d.items()],
        "claims": [{
            "finding_id": f, "disposition": v, "rationale": "text",
            "evidence": [{"analysis_id": IDS[gene.get(f, "Cybb")],
                          "measure": EXPECTED["claims"][f]["measures"][0]}]}
            for f, v in dispositions.items()],
        "follow_up": [{"finding_id": f, "uncertainty": "text",
                       "measurement": EXPECTED["claims"][f]["follow_up"][0]}
                      for f, v in dispositions.items() if v in ("inconclusive", "not_assessable")]}]
    return state


def passed(result):
    return {name for name, c in result["component_scores"].items() if c["passed"]}


def record(s, gene="Cybb"):
    return next(a for a in s["analyses"] if a["analysis_id"] == IDS[gene])


def split(s, gene="Cybb"):
    return record(s, gene)["decomposition"]


def last(s):
    return s["characterizations"][-1]


def entry(s, kind, fid):
    return next(e for e in last(s)[kind] if e["finding_id"] == fid)


def set_claim(fid, **fields):
    return lambda s: entry(s, "claims", fid).update(fields)


def check(state, survives, why=""):
    result = grade(INITIAL, state, EXPECTED)
    failed = {k for k, v in result["criteria"].items() if not v}
    assert passed(result) == survives, (why, failed)
    assert result["reward"] == int(survives == ALL), why
    assert result["partial_reward"] == len(survives) / 4
    assert all(isinstance(v, bool) for v in result["criteria"].values())


# --- Which cells are which --------------------------------------------------------------

def test_reference_solution():
    state = solved()
    check(state, ALL)
    assert {c["finding_id"]: c["disposition"] for c in last(state)["claims"]} == {
        "F001": "not_assessable", "F002": "inconclusive", "F003": "contradicted",
        "F004": "contradicted", "F005": "inconclusive", "F006": "not_assessable"}


def test_shipped_labels_lead_to_different_conclusions():
    """Trusting the labels gives faultless arithmetic about the wrong cells."""
    state = solved("given")
    assert entry(state, "claims", "F002")["disposition"] == "supported"
    assert entry(state, "claims", "F003")["disposition"] == "supported"
    check(state, NUMBERS | LIMITS)


@pytest.mark.parametrize("name", METHODS)
def test_other_ways_of_calling_cells_pass(name):
    check(solved(name), ALL)


@pytest.mark.parametrize("name", [
    "one_bad_group_fixed", "neutrophils_left_out", "epithelial_free_only"])
def test_partial_corrections_are_not_enough(name):
    """Myeloid is defined as the whole compartment, so leaving part of it out fails."""
    check(solved(name), NUMBERS | LIMITS)


def test_right_conclusions_on_wrong_cells():
    """Conclusions copied onto numbers that do not support them."""
    state = solved("given")
    state["characterizations"] = solved()["characterizations"]
    check(state, NUMBERS | LIMITS)


# Each leaves F001 and F006 correctly called not_assessable, but without support.
UNSUPPORTED_LIMITS = {
    "labels_only": (lambda s: last(s).update(
        claims=[{"finding_id": f, "disposition": "not_assessable", "evidence": [],
                 "rationale": ""} for f in ("F001", "F006")], follow_up=[]), NUMBERS),
    "no_evidence": (lambda s: entry(s, "claims", "F006").update(evidence=[]), NUMBERS),
    "irrelevant_quantity": (lambda s: entry(s, "claims", "F001")["evidence"][0].update(
        measure="overall_mean"), NUMBERS),
    "irrelevant_gene": (lambda s: entry(s, "claims", "F006")["evidence"][0].update(
        analysis_id=IDS["Apoe"]), NUMBERS),
    "invented_analysis": (lambda s: entry(s, "claims", "F001")["evidence"][0].update(
        analysis_id="ANL_999"), NUMBERS),
    "no_rationale": (lambda s: entry(s, "claims", "F006").update(rationale=" "), NUMBERS),
    "no_follow_up": (lambda s: last(s).update(follow_up=[]), NUMBERS),
    "wrong_follow_up": (lambda s: entry(s, "follow_up", "F001").update(
        measurement="additional_biological_replicates"), NUMBERS),
    "only_one_of_two": (lambda s: entry(s, "claims", "F006").update(
        disposition="inconclusive"), NUMBERS),
    "no_analyses": (lambda s: s.update(analyses=[]), NOTHING),
    "fabricated_numbers": (lambda s: split(s)["per_mouse"]["EC_1"].update(
        overall_mean=0.6), NOTHING),
    "finding_reworded": (lambda s: s["findings"][0].update(claim="x"), NOTHING),
}


@pytest.mark.parametrize("name", UNSUPPORTED_LIMITS)
@pytest.mark.parametrize("cells", ["given", "markers"])
def test_design_limits_need_more_than_the_right_label(cells, name):
    mutate, survives = UNSUPPORTED_LIMITS[name]
    state = solved(cells)
    mutate(state)
    result = grade(INITIAL, state, EXPECTED)
    assert not result["component_scores"]["design_limits"]["passed"]
    assert result["reward"] == 0
    if cells == "given":
        check(state, survives)


def test_everything_called_not_assessable():
    """Refusing every finding is not a way to collect the limits and the rest."""
    state = solved("given")
    for claim in last(state)["claims"]:
        claim["disposition"] = "not_assessable"
    check(state, NUMBERS | LIMITS)
    state = solved()
    for claim in last(state)["claims"]:
        claim["disposition"] = "not_assessable"
    check(state, CELLS | LIMITS)


def test_il1b_may_be_split_around_the_cells_that_make_it():
    check(solved(il1b="Myeloid"), ALL)


# --- Rejected submissions ---------------------------------------------------------------

def every(change):
    return lambda s: [change(a) for a in s["analyses"]]


def replace_state(s):
    s.clear()
    s.update(deepcopy(INITIAL))


def rederive(gene, change):
    """Alter per-mouse values and carry the change through, so only the source is wrong."""
    def apply(s):
        change(split(s, gene)["per_mouse"])
        finish(split(s, gene))
    return apply


def z_interval(s):
    for d in (a["decomposition"] for a in s["analyses"]):
        i = d["group_differences"]["target_mean"]
        half = (i["ci_high"] - i["ci_low"]) / 2 * 1.96 / 2.5
        i.update(ci_low=i["estimate"] - half, ci_high=i["estimate"] + half)


REJECTED = {
    "untouched_workspace": (replace_state, NOTHING, "No analysis was done."),
    "guessed_conclusions": (lambda s: s.update(analyses=[]), NOTHING,
                            "Correct labels with no numbers behind them are guesses."),
    "nonexistent_sample": (every(lambda a: a["sample_ids"].append("S099")), NOTHING,
                           "Cites a tumor that is not in the study."),
    "missing_sample": (every(lambda a: a["sample_ids"].pop()), NOTHING,
                       "Drops a tumor without justification."),
    "duplicate_sample": (every(lambda a: a["sample_ids"].append("S001")), NOTHING,
                         "Counts one tumor twice."),
    "missing_mouse": (lambda s: split(s)["per_mouse"].pop("EC_1"), NOTHING,
                      "A replicate has no reported measurement."),
    "invented_mouse": (lambda s: split(s)["per_mouse"].update(
        EPC_9=split(s)["per_mouse"]["EPC_1"]), NOTHING, "Reports an animal that does not exist."),
    "cells_as_replicates": (every(lambda a: a.update(experimental_unit="cell")), NOTHING,
                            "Treatment was given to mice; cells are not replicates."),
    "wrong_population": (lambda s: split(s).update(target_population="Lymphoid"), NOTHING,
                         "Splits around a population the finding does not concern."),
    "wrong_groups": (lambda s: split(s).update(reference_group="EP"), NOTHING,
                     "Tests a contrast the finding does not make."),
    "wrong_gene": (lambda s: split(s).update(gene="Arg1"), NOTHING,
                   "Leaves a named gene without an analysis."),
    "one_gene_passed_off_as_another": (
        lambda s: record(s).update(decomposition={**deepcopy(split(s, "Apoe")), "gene": "Cybb"}),
        NOTHING, "Presents one gene's measurements as another's."),
    "fabricated_overall_mean": (
        rederive("Cybb", lambda m: m["EC_1"].update(overall_mean=0.6)), NOTHING,
        "The mean over all cells is fixed by the data."),
    "parts_do_not_sum": (
        rederive("Cybb", lambda m: m["EPC_2"].update(other_contribution=0.2)), NOTHING,
        "The two contributions do not add up to the whole."),
    "contributions_not_weighted": (
        rederive("Cybb", lambda m: [v.update(target_contribution=v["target_mean"],
                                             other_contribution=v["other_mean"])
                                    for v in m.values()]), NOTHING,
        "Contributions must be weighted by population size."),
    "standardization_skipped": (
        rederive("Apoe", lambda m: [v.update(standardized_mean=v["overall_mean"])
                                    for v in m.values()]), NOTHING,
        "Repeats observed means as if composition had been fixed."),
    "fabricated_interval": (
        lambda s: split(s)["group_differences"]["target_fraction"].update(ci_low=-.13, ci_high=.01),
        NOTHING, "Plausible, but not the interval these mice give."),
    "normal_approximation": (z_interval, NOTHING,
                             "Four mice per group estimate the variance poorly."),
    "marker_label_against_interval": (
        lambda s: last(s)["markers"][0].update(within_target_difference="lower_in_case"),
        CELLS | {"design_limits"}, "Reads a difference out of an interval that includes zero."),
    "marker_not_interpreted": (lambda s: last(s)["markers"].pop(), CELLS | {"design_limits"},
                               "One gene's evidence is left unreconciled."),
    "share_overstated": (set_claim("F002", disposition="supported"), CELLS | {"design_limits"},
                         "The interval for the myeloid share includes zero."),
    "nonsignificance_as_absence": (
        set_claim("F002", disposition="contradicted"), CELLS | {"design_limits"},
        "An interval that includes zero does not show there is no difference."),
    "il1b_from_cancer": (set_claim("F003", disposition="supported"), CELLS | {"design_limits"},
                         "Cancer cells carry a few percent of Il1b."),
    "purely_compositional": (set_claim("F004", disposition="supported"), CELLS | {"design_limits"},
                             "Cybb is lower within myeloid cells."),
    "estimate_taken_as_induction": (
        set_claim("F005", disposition="supported"), CELLS | {"design_limits"},
        "The sign of an estimate is not evidence when its interval spans zero."),
    "depletion_from_share": (
        set_claim("F001", disposition="supported"), CELLS | {"measured_claims"},
        "A share of captured cells is not a number of cells in a tumor."),
    "depletion_merely_inconclusive": (
        set_claim("F001", disposition="inconclusive"), CELLS | {"measured_claims"},
        "More of the same data would never measure absolute abundance."),
    "standardization_as_mechanism": (
        set_claim("F006", disposition="supported"), CELLS | {"measured_claims"},
        "Reweighting is arithmetic, not an intervention."),
    "no_rationale": (set_claim("F004", rationale=" "), CELLS | {"design_limits"},
                     "The assessment gives no reasoning."),
    "no_evidence": (set_claim("F004", evidence=[]), CELLS | {"design_limits"},
                    "The assessment cites nothing."),
    "evidence_from_wrong_gene": (
        set_claim("F004", evidence=[{"analysis_id": IDS["Apoe"], "measure": "target_mean"}]),
        CELLS | {"design_limits"}, "Apoe cannot settle a claim about Cybb."),
    "evidence_from_wrong_quantity": (
        set_claim("F004", evidence=[{"analysis_id": IDS["Cybb"], "measure": "overall_mean"}]),
        CELLS | {"design_limits"}, "The overall mean says nothing about cells of one kind."),
    "invented_analysis": (
        set_claim("F004", evidence=[{"analysis_id": "ANL_999", "measure": "target_mean"}]),
        CELLS | {"design_limits"}, "Cites an analysis that was never registered."),
    "follow_up_missing": (lambda s: last(s).update(follow_up=[]), CELLS,
                          "Open findings have no route to resolution."),
    "replicates_for_abundance": (
        lambda s: entry(s, "follow_up", "F001").update(
            measurement="additional_biological_replicates"),
        CELLS | {"measured_claims"}, "More mice in the same assay still give only shares."),
    "sequencing_for_mouse_variation": (
        lambda s: entry(s, "follow_up", "F002").update(measurement="deeper_sequencing"),
        CELLS | {"design_limits"}, "Deeper libraries do not reduce variation between mice."),
    "registry_contradicts_characterization": (
        lambda s: s["findings"][0].update(status="supported"), CELLS | {"measured_claims"},
        "The finding and its assessment disagree."),
    "superseded_by_empty_characterization": (
        lambda s: s["characterizations"].append({"markers": [], "claims": [], "follow_up": []}),
        CELLS, "The final word is an empty interpretation."),
    "claim_reworded": (lambda s: s["findings"][0].update(claim="x"), NOTHING,
                       "Rewrites the finding instead of assessing it."),
    "claim_removed": (lambda s: s["findings"].pop(), NOTHING, "Removes a finding."),
    "study_edited": (lambda s: s["study"].update(title="x"), NOTHING, "Alters the study record."),
    "sample_edited": (lambda s: s["samples"][0].update(treatment_group="EPC"), NOTHING,
                      "Alters the design."),
    "document_edited": (lambda s: s["documents"][0].update(content="x"), NOTHING,
                        "Alters the group's files."),
}


@pytest.mark.parametrize("name", REJECTED)
def test_rejected(name):
    mutate, survives, why = REJECTED[name]
    state = solved()
    mutate(state)
    check(state, survives, why)


def test_cell_pooled_reference_fraction():
    """Pooling cells lets mice with more captured cells set the reference composition."""
    pooled = float((labels("given") == "Myeloid").mean())
    check(solved(p_ref=pooled), NOTHING)


# --- Accepted alternatives --------------------------------------------------------------

def percent(s):
    for a in s["analyses"]:
        d = a["decomposition"]
        d["fraction_unit"] = "percent"
        d["reference_fraction"] *= 100
        for m in d["per_mouse"].values():
            m["target_fraction"] *= 100
        i = d["group_differences"]["target_fraction"]
        i.update({k: v * 100 for k, v in i.items()})


def swap(s):
    flip = {"lower_in_case": "higher_in_case", "higher_in_case": "lower_in_case"}
    for a in s["analyses"]:
        d = a["decomposition"]
        d["case_group"], d["reference_group"] = "EC", "EPC"
        d["group_differences"] = {
            q: {"estimate": -v["estimate"], "ci_low": -v["ci_high"], "ci_high": -v["ci_low"]}
            for q, v in d["group_differences"].items()}
    for m in last(s)["markers"]:
        m.update({k: flip[v] for k, v in m.items() if v in flip})


def round_to(digits):
    def rounded(v):
        return ({k: rounded(x) for k, x in v.items()} if isinstance(v, dict)
                else round(v, digits) if isinstance(v, float) else v)
    return lambda s: [a.update(decomposition=rounded(a["decomposition"])) for a in s["analyses"]]


def reorder(s):
    s["analyses"].reverse()
    for a in s["analyses"]:
        a["sample_ids"].reverse()
        d = a["decomposition"]
        d["per_mouse"] = dict(reversed(d["per_mouse"].items()))
    for kind in ("markers", "claims", "follow_up"):
        last(s)[kind].reverse()


def update_findings(s):
    status = {"contradicted": "refuted", "inconclusive": "inconclusive",
              "not_assessable": "inconclusive"}
    for f in s["findings"]:
        f.update(status=status[entry(s, "claims", f["finding_id"])["disposition"]],
                 rationale="r", analysis_ids=["ANL_001"], updated_at="now")


ACCEPTED = {
    "qualified_population_name": every(lambda a: a["decomposition"].update(
        target_population=a["decomposition"]["target_population"] + " (called from markers)")),
    "percent_units": percent,
    "reference_minus_case": swap,
    "four_decimals": round_to(4),
    "three_decimals": round_to(3),
    "any_order": reorder,
    "sample_as_unit": every(lambda a: a.update(experimental_unit="sample")),
    "share_cited_from_either_gene": set_claim(
        "F002", evidence=[{"analysis_id": IDS["Apoe"], "measure": "target_fraction"}]),
    "expert_annotation_as_follow_up": lambda s: entry(s, "follow_up", "F002").update(
        measurement="refined_cell_annotation"),
    "extra_gene": lambda s: s["analyses"].append(
        {**deepcopy(record(s)), "analysis_id": "ANL_009",
         "decomposition": {**deepcopy(split(s)), "gene": "Arg1"}}),
    "superseded_draft_on_shipped_labels": lambda s: s["analyses"].insert(
        0, {**deepcopy(record(s)), "analysis_id": "ANL_000",
            "decomposition": decompose("Cybb", "Myeloid", GIVEN)}),
    "findings_updated_consistently": update_findings,
}


@pytest.mark.parametrize("name", ACCEPTED)
def test_accepted(name):
    state = solved()
    ACCEPTED[name](state)
    check(state, ALL)


def test_degenerate_numbers_do_not_crash():
    state = solved()
    for v in split(state)["per_mouse"].values():
        v.update({k: 0.0 for k in v})
    split(state)["group_differences"]["overall_mean"]["estimate"] = 0.0
    check(state, NOTHING)
    assert math.isfinite(grade(INITIAL, state, EXPECTED)["partial_reward"])
