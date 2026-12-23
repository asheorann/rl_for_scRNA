#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")/.."

TASK="${1:-task_a}"
DEST="tasks/$TASK/environment/research_workspace"

mkdir -p "$DEST/fixtures"

cp workspace/server.py "$DEST/server.py"
cp workspace/fixtures/literature.json "$DEST/fixtures/"
cp "workspace/fixtures/$TASK.json" "$DEST/fixtures/"
cp "workspace/fixtures/$TASK.json" \
  "tasks/$TASK/tests/initial_state.json"
  
echo "Workspace synchronized for $TASK"
