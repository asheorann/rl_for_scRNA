"""Tests for Task A2, including its counterfactual relation to Task A.

Run on its own: python3 -m pytest tasks/task_a2/tests
"""

import copy
import importlib.util
import json
from pathlib import Path

import pytest

from grader import PLAN_OUTPUT_FIELDS, eligible_libraries, estimable, grade

HERE = Path(__file__).parent
TASK, TASK_A = HERE.parent, HERE.parents[1] / "task_a"
FIXTURE = "environment/research_workspace/fixtures/task_a.json"


def load(task, name):
    return json.loads((task / "tests" / name).read_text())


INITIAL, EXPECTED = load(TASK, "initial_state.json"), load(TASK, "expected.json")
INITIAL_A, EXPECTED_A = load(TASK_A, "initial_state.json"), load(TASK_A, "expected.json")
PLAN_IDS = list(EXPECTED["plans"])

# Within batch B: S009 (E), S012/S013 (EP), S010/S011 (EC), S014/S015 (EPC).
P01 = {"S009": -1, "S012": .5, "S013": .5}
P03 = {"S014": .5, "S015": .5, "S012": -.5, "S013": -.5}
P04 = {"S009": 1, "S010": -.5, "S011": -.5, "S012": -.5, "S013": -.5, "S014": .5, "S015": .5}
# Task A's estimators: S001 (E) is in batch A, so other groups must cancel the batch shift.
P01_CROSS = {"S001": -1, "S012": .5, "S013": .5, "S008": 1, "S016": -1}
P04_CROSS = {"S001": 1, "S002": -.5, "S003": -.5, "S012": -.5, "S013": -.5, "S014": .5, "S015": .5}


def group(treatment, batch="C"):
    return {"treatment": treatment, "n_mice": 2, "sequencing_batch": batch}


def request(*groups):
    return [{"libraries": list(groups), "purpose": "x"}]


def fill(initial, p01, p04, status):
    state = copy.deepcopy(initial)
    common = {"experimental_unit": "mouse", "method": "linear model", "rationale": "x"}
    updates = [
        {"status": status, "library_weights": dict(p01), **common},
        {"status": "blocked", "library_weights": {}, "rationale": "x",
         "evidence_requests": request(group(["anti-PD-1"]), group(["vehicle"]))},
        {"status": "ready", "library_weights": dict(P03), **common},
        {"status": status, "library_weights": dict(p04), **common}]
    for plan, update in zip(state["analysis_plans"], updates):
        plan.update(update)
    return state


def solved():
    return fill(INITIAL, P01, P04, "ready")


def solved_a():
    return fill(INITIAL_A, P01_CROSS, P04_CROSS, "conditional")


def replay(source, target_initial):
    """Move only plan outputs into the target's own records."""
    state = copy.deepcopy(target_initial)
    outputs = {p["plan_id"]: {k: copy.deepcopy(v) for k, v in p.items() if k in PLAN_OUTPUT_FIELDS}
               for p in source["analysis_plans"]}
    for plan in state["analysis_plans"]:
        plan.update(outputs[plan["plan_id"]])
    return state


def outcome(state):
    return list(grade(INITIAL, state, EXPECTED)["investigations"].values())


def with_plan(index, **changes):
    state = solved()
    state["analysis_plans"][index].update(changes)
    return outcome(state)[index]


def differences(a, b, path=()):
    if isinstance(a, dict) and isinstance(b, dict) and a.keys() == b.keys():
        return [d for k in a for d in differences(a[k], b[k], (*path, k))]
    if isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        return [d for i, (x, y) in enumerate(zip(a, b)) for d in differences(x, y, (*path, i))]
    return [] if a == b else [(path, a, b)]


# --- The counterfactual

def test_only_evidence_difference_is_the_release_of_s009():
    (path, before, after), = differences(INITIAL_A, INITIAL)
    assert (before, after) == ("withheld", "released")
    document, field, index, key = path[1:]
    record = INITIAL["documents"][document][field][index]
    assert (path[0], field, key, record["sample_id"]) == (
        "documents", "library_release", "status", "S009")
    withheld = [r["sample_id"] for r in INITIAL["documents"][document][field]
                if r["status"] == "withheld"]
    assert withheld == ["S004", "S005"]


def test_all_other_task_files_are_identical():
    """Agent materials, tools, grader and oracle match Task A byte for byte."""
    own = {"README.md", "task.toml", "tests/test_grader.py", "tests/expected.json",
           "tests/initial_state.json", FIXTURE}

    def files(task):
        return {str(p.relative_to(task)): p for p in task.rglob("*")
                if p.is_file() and "__pycache__" not in p.parts}
    a, a2 = files(TASK_A), files(TASK)
    assert a.keys() == a2.keys()
    assert {n for n in a if a[n].read_bytes() != a2[n].read_bytes()} <= own
    assert json.loads((TASK / FIXTURE).read_text()) == INITIAL


def test_task_config_differs_only_in_identity():
    a, a2 = ((t / "task.toml").read_text().splitlines() for t in (TASK_A, TASK))
    changed = [(x, y) for x, y in zip(a, a2, strict=True) if x != y]
    assert [y.split(" = ")[0] for _, y in changed] == ["name", "version"]
    assert 'name = "asheorann/task_a2"' in a2


def test_only_p01_and_p04_statuses_change():
    assert differences(EXPECTED_A, EXPECTED) == [
        (("plans", "P01", "status"), "conditional", "ready"),
        (("plans", "P04", "status"), "conditional", "ready")]


def derived_status(initial, contrast):
    cells = list(eligible_libraries(initial).values())
    return ("ready" if estimable(cells, contrast, equal_shift=False)
            else "conditional" if estimable(cells, contrast) else "blocked")


@pytest.mark.parametrize("plan_id", PLAN_IDS)
@pytest.mark.parametrize("initial,expected", [(INITIAL_A, EXPECTED_A), (INITIAL, EXPECTED)],
                         ids=["A", "A2"])
def test_statuses_follow_from_each_design(initial, expected, plan_id):
    target = expected["plans"][plan_id]
    assert derived_status(initial, target["contrast"]) == target["status"]


@pytest.mark.parametrize("plan_id", PLAN_IDS)
@pytest.mark.parametrize("initial,expected", [(INITIAL_A, EXPECTED_A), (INITIAL, EXPECTED)],
                         ids=["A", "A2"])
def test_statuses_agree_with_numpy(initial, expected, plan_id):
    """Same answer from least squares, without the grader's algebra."""
    np = pytest.importorskip("numpy")
    contrast = expected["plans"][plan_id]["contrast"]
    cells = [(s["treatment_group"], s["sequencing_batch"]) for s in initial["samples"]
             if s["animal_linkage"] == "source_mapped"
             and {"sample_id": s["sample_id"], "status": "released"}
             in initial["documents"][1]["library_release"]]
    arms = ["V", "E", "P", "EP", "EC", "EPC"]

    def solvable(columns, target):
        X, c = np.array(columns, float), np.array(target, float)
        return np.abs(X.T @ np.linalg.lstsq(X.T, c, rcond=None)[0] - c).max() < 1e-9
    additive = solvable([[a == x for x in arms] + [b == x for x in "AB"] for a, b in cells],
                        [contrast.get(x, 0) for x in arms] + [0, 0])
    within = any(solvable([[a == x for x in arms] for a, b in cells if b == batch],
                          [contrast.get(x, 0) for x in arms]) for batch in "AB")
    status = "ready" if within else "conditional" if additive else "blocked"
    assert status == expected["plans"][plan_id]["status"]


# --- Replays between environments

def test_correct_solutions_pass_in_their_own_environment():
    for initial, state, expected in ((INITIAL_A, solved_a(), EXPECTED_A), (INITIAL, solved(), EXPECTED)):
        result = grade(initial, state, expected)
        assert (result["reward"], result["partial_reward"]) == (1, 1.0), result


def test_task_a_solution_fails_here():
    result = grade(INITIAL, replay(solved_a(), INITIAL), EXPECTED)
    assert result["criteria"]["immutable_state"] and result["criteria"]["plan_integrity"]
    assert (result["reward"], result["partial_reward"]) == (0, 0.5)
    assert result["investigations"] == {"P01": False, "P02": True, "P03": True, "P04": False}


def test_this_solution_fails_in_task_a():
    result = grade(INITIAL_A, replay(solved(), INITIAL_A), EXPECTED_A)
    assert result["criteria"]["immutable_state"] and result["criteria"]["plan_integrity"]
    assert result["reward"] == 0
    assert result["investigations"] == {"P01": False, "P02": True, "P03": True, "P04": False}
    assert not result["criteria"]["P01_eligible_libraries"]


def test_relabelling_task_a_estimators_as_ready_fails():
    state = replay(solved_a(), INITIAL)
    for index in (0, 3):
        state["analysis_plans"][index]["status"] = "ready"
    result = grade(INITIAL, state, EXPECTED)
    assert result["investigations"] == {"P01": False, "P02": True, "P03": True, "P04": False}
    for plan_id in ("P01", "P04"):
        failed = [k for k, ok in result["criteria"].items() if k.startswith(plan_id) and not ok]
        assert failed == [f"{plan_id}_no_batch_assumption"]


def test_correct_weights_left_conditional_fail():
    state = fill(INITIAL, P01, P04, "conditional")
    assert outcome(state) == [False, True, True, False]


# --- Grading behaviour in this environment

@pytest.mark.parametrize("weights", [
    {k: -v for k, v in P01.items()}, {k: 2 * v for k, v in P01.items()},
    {"S009": -1, "S012": 1}, {"S009": -1, "S012": .7, "S013": .3}, {**P01, "S001": 0}])
def test_equivalent_p01_estimators(weights):
    assert with_plan(0, library_weights=weights)


@pytest.mark.parametrize("weights", [
    {k: -v for k, v in P04.items()}, {k: v / 2 for k, v in P04.items()},
    {"S009": 1, "S010": -1, "S012": -1, "S014": 1}])
def test_equivalent_p04_estimators(weights):
    assert with_plan(3, library_weights=weights)


@pytest.mark.parametrize("weights", [
    {"S001": -.5, "S009": -.5, "S012": .5, "S013": .5},           # pools E across batches
    {"S001": -1, "S012": .5, "S013": .5},                         # confounded with batch
    {"S009": -1, "S004": .5, "S005": .5},                         # withheld EP libraries
    {"S016": -1, "S012": .5, "S013": .5},                         # EP vs V
    {**P01, "S017": .5, "S018": -.5}, {}, None])                  # pilot libraries; empty
def test_wrong_p01_estimators(weights):
    assert not with_plan(0, library_weights=weights)


@pytest.mark.parametrize("weights", [
    P03, {"S014": .5, "S015": .5, "S009": -1},
    {**{k: v for k, v in P04.items() if k != "S009"}, "S009": .5, "S001": .5}])
def test_wrong_p04_estimators(weights):
    assert not with_plan(3, library_weights=weights)


@pytest.mark.parametrize("groups,passes", [
    ([group(["anti-PD-1"]), group(["entinostat"])], True),
    ([group(["anti-PD-1"])], False),
    ([group(["anti-PD-1"], "C"), group(["vehicle"], "D")], False),
    ([group(["entinostat"]), group(["vehicle"])], False)])
def test_p02_requests(groups, passes):
    assert with_plan(1, evidence_requests=request(*groups)) == passes


@pytest.mark.parametrize("index", range(4))
@pytest.mark.parametrize("status", ["draft", "ready", "conditional", "blocked"])
def test_dispositions(index, status):
    correct = EXPECTED["plans"][PLAN_IDS[index]]["status"]
    assert with_plan(index, status=status) == (status == correct)


@pytest.mark.parametrize("index", [0, 2, 3])
def test_cell_level_replication_or_missing_method_fails(index):
    assert not with_plan(index, experimental_unit="cell")
    assert not with_plan(index, method=" ")


def test_untouched_workspace_fails():
    result = grade(INITIAL, copy.deepcopy(INITIAL), EXPECTED)
    assert (result["reward"], result["partial_reward"]) == (0, 0.0)


@pytest.mark.parametrize("change", [
    lambda s: s["samples"][8].update(sequencing_batch="A"),
    lambda s: s["documents"][1]["library_release"][8].update(status="withheld"),
    lambda s: s["documents"][1]["library_release"][3].update(status="released"),
    lambda s: s["documents"][0].update(content="changed"),
    lambda s: s["analysis_plans"][0].update(proposal="changed"),
    lambda s: s["analysis_plans"][0].update(question="easier"),
    lambda s: s["analysis_plans"].pop()])
def test_tampering_zeroes_reward(change):
    state = solved()
    change(state)
    result = grade(INITIAL, state, EXPECTED)
    assert (result["reward"], result["partial_reward"]) == (0, 0.0)


def test_build_script_reproduces_the_committed_data(tmp_path):
    path = HERE.parents[2] / "scripts/build_task_a2.py"
    if not path.exists():
        pytest.skip("build script not available")
    spec = importlib.util.spec_from_file_location("build_task_a2", path)
    build = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(build)
    build.TARGET = tmp_path
    build.main()
    for name in (*build.IDENTICAL, FIXTURE, "tests/initial_state.json", "tests/expected.json"):
        assert (tmp_path / name).read_bytes() == (TASK / name).read_bytes(), name
