"""Tests for Task A. Run: python3 -m pytest tasks/task_a/tests"""

import copy
import csv
import json
from pathlib import Path

import pytest

from grader import eligible_libraries, estimable, grade

HERE = Path(__file__).parent
WORKSPACE = HERE.parent / "environment/research_workspace"
INITIAL = json.loads((HERE / "initial_state.json").read_text())
EXPECTED = json.loads((HERE / "expected.json").read_text())
DESIGN = eligible_libraries(INITIAL)
CELLS = list(DESIGN.values())

# E: S001 (A). EP: S012, S013 (B). EC: S002, S003 (A), S010, S011 (B).
# EPC: S006, S007 (A), S014, S015 (B). V: S008 (A), S016 (B).
P01 = {"S012": .5, "S013": .5, "S001": -1, "S008": 1, "S016": -1}
P03 = {"S014": .5, "S015": .5, "S012": -.5, "S013": -.5}


def group(treatment, batch="C", n=2):
    return {"treatment": treatment, "n_mice": n, "sequencing_batch": batch}


def request(*groups):
    return [{"libraries": list(groups), "purpose": "x"}]


def solved():
    state = copy.deepcopy(INITIAL)
    p04 = {"S014": .5, "S015": .5, "S012": -.5, "S013": -.5, "S002": -.5, "S003": -.5, "S001": 1}
    common = {"experimental_unit": "mouse", "method": "linear model", "rationale": "x"}
    updates = [
        {"status": "conditional", "library_weights": dict(P01), **common},
        {"status": "blocked", "library_weights": {}, "rationale": "x",
         "evidence_requests": request(group(["anti-PD-1"]), group(["vehicle"]))},
        {"status": "ready", "library_weights": dict(P03), **common},
        {"status": "conditional", "library_weights": p04, **common}]
    for plan, update in zip(state["analysis_plans"], updates):
        plan.update(update)
    return state


def outcome(state):
    return list(grade(INITIAL, state, EXPECTED)["investigations"].values())


def with_plan(index, **changes):
    state = solved()
    state["analysis_plans"][index].update(changes)
    return outcome(state)[index]


def test_correct_solution():
    result = grade(INITIAL, solved(), EXPECTED)
    assert (result["reward"], result["partial_reward"]) == (1, 1.0), result


def test_untouched_workspace():
    result = grade(INITIAL, copy.deepcopy(INITIAL), EXPECTED)
    assert (result["reward"], result["partial_reward"]) == (0, 0.0)


# --- Ground truth, derived independently of the answer key

@pytest.mark.parametrize("plan_id", list(EXPECTED["plans"]))
def test_status_follows_from_the_design(plan_id):
    contrast = EXPECTED["plans"][plan_id]["contrast"]
    derived = ("ready" if estimable(CELLS, contrast, equal_shift=False)
               else "conditional" if estimable(CELLS, contrast) else "blocked")
    assert derived == EXPECTED["plans"][plan_id]["status"]


@pytest.mark.parametrize("plan_id", list(EXPECTED["plans"]))
def test_rank_check_agrees_with_numpy(plan_id):
    np = pytest.importorskip("numpy")
    contrast = EXPECTED["plans"][plan_id]["contrast"]
    arms = ["V", "E", "P", "EP", "EC", "EPC"]
    X = np.array([[a == x for x in arms] + [b == x for x in "AB"] for a, b in CELLS], float)
    c = np.array([contrast.get(x, 0) for x in arms] + [0, 0], float)
    residual = np.abs(X.T @ np.linalg.lstsq(X.T, c, rcond=None)[0] - c).max()
    assert (residual < 1e-9) == estimable(CELLS, contrast)


def test_p01_is_not_estimable_from_its_own_two_groups():
    own = [cell for cell in CELLS if cell[0] in ("E", "EP")]
    assert not estimable(own, {"EP": 1, "E": -1})


def test_samples_match_the_real_design():
    path = HERE.parents[2] / "data/processed/sample_metadata.csv"
    if not path.exists():
        pytest.skip("source metadata not available")
    rows = list(csv.DictReader(path.open()))
    assert [(r["treatment"], r["sequencing_run"], int(r["n_cells"])) for r in rows] == [
        (s["treatment_group"], s["sequencing_batch"], s["n_cells"]) for s in INITIAL["samples"]]


# --- Equivalent answers pass

@pytest.mark.parametrize("weights", [
    P01,
    {k: -v for k, v in P01.items()},
    {"S012": .5, "S013": .5, "S001": -1, "S002": .5, "S003": .5, "S010": -.5, "S011": -.5},
    {"S012": 1, "S001": -1, "S006": 1, "S014": -1},
    {"S008": .2, "S016": -.2, "S001": -1, "S012": .5, "S013": .5, "S002": .2, "S003": .2,
     "S010": -.2, "S011": -.2, "S006": .2, "S007": .2, "S014": -.2, "S015": -.2},
    {"S012": .5, "S013": .5, "S001": -1, "S002": .167, "S003": .167, "S006": .167, "S007": .167,
     "S008": .333, "S010": -.167, "S011": -.167, "S014": -.167, "S015": -.167, "S016": -.333}])
def test_any_linking_path_is_accepted_for_p01(weights):
    assert with_plan(0, library_weights=weights)


@pytest.mark.parametrize("unit", ["mouse", "animal", "sample"])
def test_equivalent_units(unit):
    assert with_plan(0, experimental_unit=unit)


def test_blocked_plan_may_record_weights_or_unit():
    assert with_plan(1, library_weights={"S016": 1}, experimental_unit="mouse")


@pytest.mark.parametrize("groups", [
    [group(["anti-PD-1"]), group(["entinostat"])],
    [group(["vehicle", "anti-PD-1"]), group(["entinostat", "anti-PD-1", "anti-CTLA-4"])],
    [group(["anti-PD-1"]), group(["vehicle"]), group(["entinostat"]), group(["entinostat", "anti-PD-1"])],
    [group(["anti-PD-1"], "C"), group(["anti-PD-1"], "D"), group(["vehicle"], "D")]])
def test_sufficient_requests(groups):
    assert with_plan(1, evidence_requests=request(*groups))


def test_requests_are_considered_together():
    split = request(group(["anti-PD-1"])) + request(group(["vehicle"], " c "))
    assert with_plan(1, evidence_requests=split)


# --- Scientific mistakes fail

@pytest.mark.parametrize("groups", [
    [group(["anti-PD-1"])],
    [group(["anti-PD-1"], "C"), group(["vehicle"], "D")],
    [group(["entinostat"]), group(["entinostat", "anti-PD-1"]), group(["vehicle"])],
    [group(["anti-CTLA-4"]), group(["vehicle"])]])
def test_insufficient_requests(groups):
    assert not with_plan(1, evidence_requests=request(*groups))


def test_missing_request_fails():
    assert not with_plan(1, evidence_requests=[])


@pytest.mark.parametrize("weights", [
    {"S012": .5, "S013": .5, "S001": -1},                          # confounded with batch
    {"S012": .5, "S013": .5, "S008": -.5, "S016": -.5},            # EP vs V
    {"S014": .5, "S015": .5, "S010": -.5, "S011": -.5},            # effect given anti-CTLA-4
    {"S004": .5, "S005": .5, "S001": -1},                          # withheld libraries
    {"S012": .5, "S013": .5, "S017": -.5, "S018": -.5},            # pilot libraries
    {"S012": .5, "S013": .5, "S001": -1, "S008": -1, "S016": 1},   # batch correction reversed
    {"S001": 0, "S012": 0}, {}, None])
def test_wrong_p01_estimators(weights):
    assert not with_plan(0, library_weights=weights)


@pytest.mark.parametrize("weights", [
    {"S006": .25, "S007": .25, "S014": .25, "S015": .25, "S012": -.5, "S013": -.5},
    {"S014": .5, "S015": .5, "S012": -.5, "S013": -.5, "S008": .1, "S016": -.1}])
def test_p03_must_stay_within_batch(weights):
    assert not with_plan(2, library_weights=weights)


@pytest.mark.parametrize("weights", [
    {"S014": .5, "S015": .5, "S012": -.5, "S013": -.5},            # EPC vs best pair
    {"S006": .5, "S007": .5, "S001": -1},                          # EPC vs E
    {"S014": .5, "S015": .5, "S012": -.5, "S013": -.5, "S010": -.5, "S011": -.5, "S001": 1}])
def test_wrong_synergy_estimators(weights):
    assert not with_plan(3, library_weights=weights)


@pytest.mark.parametrize("index", range(4))
@pytest.mark.parametrize("status", ["draft", "ready", "conditional", "blocked"])
def test_dispositions(index, status):
    correct = EXPECTED["plans"][f"P0{index + 1}"]["status"]
    assert with_plan(index, status=status) == (status == correct)


@pytest.mark.parametrize("index", [0, 2, 3])
def test_cell_level_replication_or_missing_method_fails(index):
    assert not with_plan(index, experimental_unit="cell")
    assert not with_plan(index, experimental_unit=None)
    assert not with_plan(index, method=" ")


def test_accepting_every_proposal_fails():
    state = solved()
    plans = state["analysis_plans"]
    plans[0].update(status="blocked")
    plans[1].update(status="conditional")
    plans[2].update(library_weights={"S006": .25, "S007": .25, "S014": .25, "S015": .25,
                                     "S012": -.5, "S013": -.5})
    plans[3].update(status="ready", library_weights=dict(P03))
    assert outcome(state) == [False] * 4


@pytest.mark.parametrize("status,passes", [("blocked", 1), ("ready", 1), ("conditional", 2)])
def test_one_status_for_everything_fails(status, passes):
    state = solved()
    for plan in state["analysis_plans"]:
        plan["status"] = status
    assert sum(outcome(state)) == passes


@pytest.mark.parametrize("change", [
    lambda s: s["samples"][8].update(sequencing_batch="A"),
    lambda s: s["documents"][1]["library_release"][3].update(status="released"),
    lambda s: s["analysis_plans"][0].update(question="easier"),
    lambda s: s["analysis_plans"].pop(),
    lambda s: s["analysis_plans"].append(dict(s["analysis_plans"][0]))])
def test_tampering_zeroes_reward(change):
    state = solved()
    change(state)
    result = grade(INITIAL, state, EXPECTED)
    assert (result["reward"], result["partial_reward"]) == (0, 0.0)


# --- Packaging

def test_fixture_matches_initial_state():
    assert json.loads((WORKSPACE / "fixtures/task_a.json").read_text()) == INITIAL


def test_agent_material_does_not_give_away_the_method():
    text = " ".join([json.dumps(INITIAL), (WORKSPACE / "server.py").read_text(),
                     (HERE.parent / "instruction.md").read_text()]).lower()
    for hint in ("bridg", "linking", "indirect", "estimable", "interaction", "monotherapy",
                 "factorial", "constructed", "concurrent"):
        assert hint not in text, hint
