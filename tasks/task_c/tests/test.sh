#!/bin/bash
set -euo pipefail

mkdir -p /logs/verifier

python3 /tests/grader.py /workspace/runtime/state.json | tee /logs/verifier/criteria.json

python3 - <<'PY'
import json
from pathlib import Path

logs = Path("/logs/verifier")
result = json.loads((logs / "criteria.json").read_text())
(logs / "reward.txt").write_text(f"{result['reward']}\n")
PY
