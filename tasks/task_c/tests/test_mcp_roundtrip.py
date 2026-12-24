"""Tests for expression decompositions and characterizations.

Uses the real MCP package when it is installed, so arguments pass through the published
tool schemas, and grades the state file that those calls leave behind.
"""

import asyncio
import importlib
import json
import os
import sys
from copy import deepcopy
from pathlib import Path

import pytest

pytest.importorskip("mcp.server.fastmcp")

ROOT = Path(__file__).resolve().parents[3]
TASK = ROOT / "tasks/task_c/tests"
sys.path[:0] = [str(ROOT / "workspace"), str(TASK)]


@pytest.fixture
def server(tmp_path, monkeypatch):
    """The server, running from a copy so the working tree's state is untouched."""
    (tmp_path / "server.py").write_text((ROOT / "workspace/server.py").read_text())
    (tmp_path / "fixtures").mkdir()
    (tmp_path / "fixtures/task_c.json").write_text(
        (ROOT / "workspace/fixtures/task_c.json").read_text())
    monkeypatch.setenv("RESEARCH_FIXTURE", "task_c.json")
    monkeypatch.syspath_prepend(str(tmp_path))
    monkeypatch.delitem(sys.modules, "server", raising=False)
    module = importlib.import_module("server")
    assert Path(module.__file__).parent == tmp_path
    yield module
    sys.modules.pop("server", None)


def call(server, tool, **arguments):
    return asyncio.run(server.mcp.call_tool(tool, json.loads(json.dumps(arguments))))


@pytest.fixture
def submission():
    import test_grader
    state = test_grader.solved()
    analyses = [{k: a[k] for k in
                 ("title", "sample_ids", "experimental_unit", "method", "decomposition")}
                for a in state["analyses"]]
    final = state["characterizations"][0]
    return analyses, {k: final[k] for k in ("markers", "claims", "follow_up", "summary")}


def submit(server, submission):
    analyses, characterization = submission
    for analysis in analyses:
        call(server, "register_analysis", **analysis)
    call(server, "register_characterization", **characterization)


def test_state_left_by_mcp_calls_earns_full_reward(server, submission):
    import grader
    submit(server, submission)
    result = grader.grade(*(json.loads(p.read_text()) for p in (
        TASK / "initial_state.json", server.STATE, TASK / "expected.json")))
    assert result["reward"] == 1, {k for k, v in result["criteria"].items() if not v}


def test_evidence_is_resolved_to_registered_values(server, submission):
    submit(server, submission)
    stored = server.read_state()["characterizations"][0]["claims"][3]
    assert stored["evidence"][0]["gene"] == "Cybb"
    assert stored["evidence"][0]["value"] == (
        submission[0][1]["decomposition"]["group_differences"]["target_mean"])


def test_share_of_expression_can_be_cited(server, submission):
    submit(server, submission)
    cited = server.read_state()["characterizations"][0]["claims"][2]["evidence"][0]
    mice = submission[0][2]["decomposition"]["per_mouse"].values()
    assert (cited["gene"], cited["measure"]) == ("Il1b", "target_share_of_expression")
    assert cited["value"] == pytest.approx(
        sum(m["target_contribution"] / m["overall_mean"] for m in mice) / len(mice))


def change(path, value):
    def apply(target):
        for key in path[:-1]:
            target = target[key]
        target[path[-1]] = value
    return apply


@pytest.mark.parametrize("mutate", [
    change(["claims", 0, "finding_id"], "F999"),
    change(["claims", 0, "finding_id"], "F002"),
    change(["claims", 0, "evidence"], []),
    change(["claims", 0, "evidence", 0, "analysis_id"], "ANL_999"),
    change(["claims", 0, "disposition"], "probably"),
    change(["claims", 0, "rationale"], ""),
    change(["markers", 0, "analysis_id"], "ANL_002"),
    change(["follow_up", 0, "measurement"], "anything"),
], ids=["unknown_finding", "repeated_finding", "no_evidence", "unknown_analysis",
        "unknown_disposition", "empty_rationale", "repeated_gene", "unknown_measurement"])
def test_invalid_characterization_is_not_stored(server, submission, mutate):
    analyses, characterization = submission
    mutate(characterization)
    with pytest.raises(Exception):
        submit(server, (analyses, characterization))
    assert server.read_state()["characterizations"] == []


@pytest.mark.parametrize("mutate", [
    change(["decomposition", "case_group"], "XYZ"),
    change(["decomposition", "per_mouse", "EPC_1", "target_fraction"], 15.9),
    change(["decomposition", "per_mouse", "EPC_1", "target_mean"], float("nan")),
    lambda a: a["decomposition"]["per_mouse"].update(
        EPC_9=deepcopy(a["decomposition"]["per_mouse"]["EPC_1"])),
    lambda a: a["decomposition"]["group_differences"].pop("standardized_mean"),
], ids=["unknown_group", "percent_as_proportion", "non_finite", "unknown_mouse",
        "missing_quantity"])
def test_invalid_decomposition_is_not_stored(server, submission, mutate):
    analysis = submission[0][0]
    mutate(analysis)
    with pytest.raises(Exception):
        call(server, "register_analysis", **analysis)
    assert server.read_state()["analyses"] == []
