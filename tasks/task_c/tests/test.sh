#!/bin/bash
set -e

mkdir -p /logs/verifier

PYTHONPATH=/tests python3 - <<'PY'
import json
from pathlib import Path

from grader import grade

initial = json.loads(
    Path("/tests/initial_state.json").read_text()
)

final = json.loads(
    Path("/workspace/runtime/state.json").read_text()
)

expected = json.loads(
    Path("/tests/expected.json").read_text()
)

result = grade(initial, final, expected)

Path("/logs/verifier/criteria.json").write_text(
    json.dumps(result, indent=2)
)

Path("/logs/verifier/reward.txt").write_text(
    str(result["reward"]) + "\n"
)

print(json.dumps(result, indent=2))
PY
