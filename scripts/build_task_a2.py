"""Build tasks/task_a2, the counterfactual of Task A, from tasks/task_a.

The only change to the evidence is that library S009 is released. Everything the
agent sees apart from that, and the grader and oracle, is copied byte for byte.
Task A is only read. README.md, task.toml and tests/test_grader.py belong to A2.
"""

import json
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE, TARGET = ROOT / "tasks/task_a", ROOT / "tasks/task_a2"
RELEASED = "S009"
STATUSES = {"P01": "ready", "P02": "blocked", "P03": "ready", "P04": "ready"}
IDENTICAL = [
    ".gitignore", "instruction.md", "solution/solve.sh",
    "environment/Dockerfile", "environment/docker-compose.yaml",
    "environment/research_workspace/Dockerfile",
    "environment/research_workspace/server.py",
    "environment/research_workspace/fixtures/literature.json",
    "tests/Dockerfile", "tests/test.sh", "tests/test_outputs.py", "tests/grader.py"]


def main():
    for name in IDENTICAL:
        (TARGET / name).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(SOURCE / name, TARGET / name)

    state = json.loads((SOURCE / "tests/initial_state.json").read_text())
    records = [r for d in state["documents"] for r in d.get("library_release", [])
               if r["sample_id"] == RELEASED]
    assert [r["status"] for r in records] == ["withheld"]
    records[0]["status"] = "released"
    text = json.dumps(state, indent=2) + "\n"
    (TARGET / "environment/research_workspace/fixtures/task_a.json").write_text(text)
    (TARGET / "tests/initial_state.json").write_text(text)

    expected = json.loads((SOURCE / "tests/expected.json").read_text())
    assert expected["plans"].keys() == STATUSES.keys()
    for plan_id, status in STATUSES.items():
        expected["plans"][plan_id]["status"] = status
    (TARGET / "tests/expected.json").write_text(json.dumps(expected, indent=2) + "\n")


if __name__ == "__main__":
    main()
