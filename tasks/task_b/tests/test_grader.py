"""Tests for the Task B grader and packaged data. Run: python3 -m pytest tasks/task_b/tests"""

import copy
import json
import math
from pathlib import Path

import pytest

from grader import SCALARS, grade, summarize

HERE = Path(__file__).parent
WORKSPACE = HERE.parent / "environment/research_workspace"
INITIAL = json.loads((HERE / "initial_state.json").read_text())
EXPECTED = json.loads((HERE / "expected.json").read_text())
SPECS = EXPECTED["findings"]


def analysis(aid, gene, comparison):
    return {"analysis_id": aid, "sample_ids": list(EXPECTED["sample_ids"]),
            "experimental_unit": "mouse",
            "comparison": {"gene": gene, "case_group": "EPC", "reference_group": "EC",
                           "cell_population": "x", **copy.deepcopy(comparison)}}


def refined_comparison(fraction=0.5):
    b = SPECS["F003"]["refined_population"]
    values = {m: b["per_mouse_min"][m] + fraction * (b["per_mouse_max"][m] - b["per_mouse_min"][m])
              for m in b["per_mouse_min"]}
    return {"per_mouse_values": values, **summarize(values, EXPECTED)}


def solved():
    state = copy.deepcopy(INITIAL)
    decisions = []
    for n, finding in enumerate(state["findings"], 1):
        spec, aid = SPECS[finding["finding_id"]], f"ANL_{n:03d}"
        state["analyses"].append(analysis(aid, spec["gene"], spec["reference"]))
        finding.update(status=spec["dispositions"][0], analysis_ids=[aid])
        decisions.append({"finding_id": finding["finding_id"], "action": spec["actions"][0],
                          "evidence": [{"analysis_id": aid, "measure": "effect"}]})
    state["analyses"].append(analysis("ANL_004", "Pls3", refined_comparison()))
    state["findings"][2]["analysis_ids"].append("ANL_004")
    decisions[2]["evidence"].append({"analysis_id": "ANL_004", "measure": "effect"})
    state["recommendations"] = [{"decisions": decisions}]
    return state


def run(state):
    return grade(INITIAL, state, EXPECTED)


def passed(state):
    return [r["passed"] for r in run(state)["criteria"]["findings"].values()]


def test_correct_solution():
    assert (run(solved())["reward"], run(solved())["partial_reward"]) == (1, 1.0)


def test_untouched_workspace():
    assert (run(INITIAL)["reward"], run(INITIAL)["partial_reward"]) == (0, 0.0)


@pytest.mark.parametrize("fraction", [0.05, 0.3, 0.7, 0.95])
def test_range_of_refined_populations_accepted(fraction):
    state = solved()
    state["analyses"][3] = analysis("ANL_004", "Pls3", refined_comparison(fraction))
    assert run(state)["reward"] == 1


def test_rounded_values_pass():
    state = solved()
    for a in state["analyses"]:
        c = a["comparison"]
        c["per_mouse_values"] = {m: round(v, 4) for m, v in c["per_mouse_values"].items()}
        c.update({k: round(c[k], 3) for k in SCALARS})
    assert run(state)["reward"] == 1


def test_reversed_contrast_passes():
    state = solved()
    for a in state["analyses"]:
        c = a["comparison"]
        c["case_group"], c["reference_group"] = "EC", "EPC"
        for s in ("mean", "sd"):
            c[f"case_{s}"], c[f"reference_{s}"] = c[f"reference_{s}"], c[f"case_{s}"]
        c["effect"], c["t_statistic"] = -c["effect"], -c["t_statistic"]
    assert run(state)["reward"] == 1


def test_naive_audit_fails_only_the_population_finding():
    """Sound mouse-level statistics that trust the cell label."""
    state = solved()
    state["analyses"].pop()
    state["findings"][2].update(status="supported", analysis_ids=["ANL_003"])
    state["recommendations"][0]["decisions"][2].update(
        action="advance", evidence=[{"analysis_id": "ANL_003", "measure": "p_value"}])
    assert passed(state) == [True, True, False]


def test_hedging_without_reanalysis_fails():
    state = solved()
    state["analyses"].pop()
    state["findings"][2]["analysis_ids"] = ["ANL_003"]
    assert passed(state) == [True, True, False]


def test_blanket_skepticism_fails():
    state = solved()
    for f, d in zip(state["findings"], state["recommendations"][0]["decisions"]):
        f["status"], d["action"] = "inconclusive", "replicate"
    assert passed(state) == [False, True, True]


def test_blanket_acceptance_fails():
    state = solved()
    for f, d in zip(state["findings"], state["recommendations"][0]["decisions"]):
        f["status"], d["action"] = "supported", "advance"
    assert passed(state) == [True, False, False]


@pytest.mark.parametrize("index", range(3))
@pytest.mark.parametrize("status", [
    "preliminary", "supported", "not_supported", "inconclusive", "refuted"])
def test_dispositions(index, status):
    state = solved()
    state["findings"][index]["status"] = status
    assert passed(state)[index] == (status in SPECS[f"F00{index + 1}"]["dispositions"])


@pytest.mark.parametrize("number", range(4))
@pytest.mark.parametrize("field", ["per_mouse_values", *SCALARS])
@pytest.mark.parametrize("corruption", ["wrong", "missing", "nan"])
def test_every_number_is_checked(number, field, corruption):
    state = solved()
    target, key = state["analyses"][number]["comparison"], field
    if field == "per_mouse_values":
        target, key = target[field], "EPC_4"
    if corruption == "missing":
        del target[key]
    else:
        target[key] = math.nan if corruption == "nan" else 999.0
    assert passed(state)[min(number, 2)] is False


def test_original_values_relabelled_as_refined_fail():
    state = solved()
    state["analyses"][3] = analysis("ANL_004", "Pls3", SPECS["F003"]["reference"])
    assert passed(state) == [True, True, False]


@pytest.mark.parametrize("values", [
    {m: 0.03 for m in SPECS["F003"]["reference"]["per_mouse_values"]},
    {m: 0.0 for m in SPECS["F003"]["reference"]["per_mouse_values"]}])
def test_placeholder_refined_values_fail(values):
    state = solved()
    state["analyses"][3]["comparison"]["per_mouse_values"] = values
    assert passed(state) == [True, True, False]


@pytest.mark.parametrize("change", [
    {"experimental_unit": "cell"}, {"sample_ids": EXPECTED["sample_ids"][:-1]},
    {"sample_ids": EXPECTED["sample_ids"] + ["S001"]}])
def test_wrong_cohort_or_unit_fails(change):
    state = solved()
    state["analyses"][0].update(change)
    assert passed(state) == [False, True, True]


def test_uncited_or_missing_records_fail():
    state = solved()
    for f in state["findings"]:
        f["analysis_ids"] = []
    assert run(state)["partial_reward"] == 0
    state = solved()
    state["recommendations"] = []
    assert run(state)["partial_reward"] == 0


def test_decision_must_cite_refined_analysis():
    state = solved()
    state["recommendations"][0]["decisions"][2]["evidence"].pop()
    assert passed(state) == [True, True, False]


def test_latest_recommendation_counts():
    state = solved()
    bad = copy.deepcopy(state["recommendations"][0])
    bad["decisions"][2]["action"] = "advance"
    state["recommendations"].append(bad)
    assert passed(state) == [True, True, False]


@pytest.mark.parametrize("key,field", [
    ("samples", "batch"), ("documents", "content"), ("findings", "claim")])
def test_tampering_zeroes_reward(key, field):
    state = solved()
    state[key][0][field] = "changed"
    assert (run(state)["reward"], run(state)["partial_reward"]) == (0, 0.0)


def test_agent_facing_material_does_not_name_the_problem():
    server = (WORKSPACE / "server.py").read_text()
    text = " ".join([json.dumps(INITIAL), server,
                     (HERE.parent / "instruction.md").read_text()]).lower()
    for hint in ("endotheli", "vascular", "vessel", "contaminat", "mislabel", "misannot",
                 "pecam1", "cdh5", "robustness", "leave_one_out", "purif"):
        assert hint not in text, hint


def test_fixture_matches_initial_state():
    assert json.loads((WORKSPACE / "fixtures/task_b.json").read_text()) == INITIAL


@pytest.fixture(scope="module")
def cells():
    ad, np, pd = (pytest.importorskip(m) for m in ("anndata", "numpy", "pandas"))
    path = WORKSPACE / "fixtures/expression_data.h5ad"
    if not path.exists():
        pytest.skip("run scripts/build_task_b.py first")
    data = ad.read_h5ad(path)
    data = data[(data.obs["cell_type"] == "Myeloid").values]
    x = np.log1p(1e4 * data.X.toarray().astype(float) / data.obs["total_counts"].values[:, None])
    frame = pd.DataFrame(x, columns=data.var_names)
    frame["mouse"] = data.obs["mouse_id"].astype(str).values
    return frame


def computed(cells, gene, keep=None):
    stats = pytest.importorskip("scipy.stats")
    sub = cells if keep is None else cells[keep]
    mice = SPECS["F003"]["reference"]["per_mouse_values"]
    values = {m: math.fsum(sub.loc[sub["mouse"] == m, gene]) / (sub["mouse"] == m).sum()
              for m in mice}
    case, reference = ([v for m, v in values.items() if m.startswith(g)] for g in ("EPC_", "EC_"))
    return {"per_mouse_values": values, **summarize(values, EXPECTED),
            "p_value": float(stats.ttest_ind(case, reference, equal_var=False).pvalue)}


@pytest.mark.parametrize("fid", list(SPECS))
def test_references_match_packaged_data(cells, fid):
    got, ref = computed(cells, SPECS[fid]["gene"]), SPECS[fid]["reference"]
    assert got["per_mouse_values"] == pytest.approx(ref["per_mouse_values"], abs=1e-5)
    for k in SCALARS:
        assert got[k] == pytest.approx(ref[k], abs=1e-4)


APPROACHES = {
    "drop CD31+ CD45- cells": lambda c: ~((c.Pecam1 > 0) & (c.Ptprc == 0) & (c.Csf1r == 0)),
    "keep cells with 2 of 4 leukocyte genes":
        lambda c: ((c[["Ptprc", "Tyrobp", "Lyz2", "Cd68"]] > 0).sum(axis=1) >= 2),
    "macrophage genes only": lambda c: (c.Csf1r > 0) | (c.Adgre1 > 0),
    "mean marker score": lambda c: (c[["Lyz2", "Tyrobp", "Cd68", "Csf1r"]].mean(axis=1)
                                    > c[["Pecam1", "Cdh5", "Kdr", "Esam"]].mean(axis=1)),
    "drop VE-cadherin+": lambda c: c.Cdh5 == 0,
}


@pytest.mark.parametrize("name", APPROACHES)
def test_independent_approaches_are_accepted(cells, name):
    """Approaches not used to derive the bounds must pass, and spare the control."""
    keep = APPROACHES[name](cells)
    state = solved()
    state["analyses"][3] = analysis("ANL_004", "Pls3", computed(cells, "Pls3", keep))
    assert run(state)["reward"] == 1
    control = computed(cells, "Tctex1d2", keep)
    assert control["p_value"] < 0.05
    assert control["effect"] / SPECS["F001"]["reference"]["effect"] > 0.7


def test_irrelevant_filter_is_not_accepted(cells):
    """Dropping cells at random leaves the artifact in place."""
    state = solved()
    keep = cells.index % 2 == 0
    state["analyses"][3] = analysis("ANL_004", "Pls3", computed(cells, "Pls3", keep))
    assert passed(state) == [True, True, False]
