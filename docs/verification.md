# Verification

## Local test results

Run on 2026-12-23 in a scratch copy of the current files, so nothing was written to `tasks/`.

| Suite | Collected | Passed | Skipped | Failed |
|---|---|---|---|---|
| `tasks/task_a/tests/test_grader.py` | 76 | 76 | 0 | 0 |
| `tasks/task_a2/tests/test_grader.py` | 75 | 75 | 0 | 0 |
| `tasks/task_b/tests/test_grader.py` | 146 | 146 | 0 | 0 |
| `tasks/task_c/tests/test_grader.py` | 93 | 93 | 0 | 0 |
| `tasks/task_c/tests/test_mcp_roundtrip.py` | 16 | 16 | 0 | 0 |
| `workspace/tests` | 57 | 57 | 0 | 0 |

On a fresh clone, one Task A test skips without `data/processed/sample_metadata.csv`. Task B
tests that read cells skip without its expression file, and Task C's grader tests cannot start
without theirs.

`tests/test_outputs.py` in Tasks A and A2 is an unused Harbor template that always passes. It
is not counted.

`requirements.txt` pins the versions used: Python 3.10.12, pytest 9.2.0, numpy 1.26.4, scipy 1.15.3, pandas 2.3.3, anndata
0.10.5.post1, scikit-learn 1.7.2. Task C's tool-level tests ran on Python 3.12:

```bash
uv run --no-project --python 3.12 --with "mcp>=1.9,<2" --with anndata==0.11.4 \
  --with "numpy<2.3" --with "pandas<3" --with "scipy<1.16" --with pytest \
  python -m pytest -p no:cacheprovider tasks/task_c/tests/test_mcp_roundtrip.py
```

## How tests are counted

Counts are of parametrized cases.

- **Rejection case:** a flawed submission that must lose credit.
- **Alternative case:** a submission that differs from the reference and must still pass.
- **Other:** everything else, including tests that mix accepted and rejected inputs.

| Task | Rejection | Alternative | Other |
|---|---|---|---|
| A | 32 | 15 | 29: dispositions (16), answer-key derivation (9), reference solution, real-design check, packaging (2) |
| A2 | 25 | 8 | 42: dispositions (16), answer-key derivation (16), evidence requests (4), packaging and differences from Task A (5), reference solution |
| B | 114 | 11 | 21: dispositions (15), answers recomputed from data (3), packaging and leakage (2), reference solution |
| C | 75 | 17 | 1: reference solution |

Task C's 16 tool-level tests are separate: 13 invalid submissions refused by the tools, and 3
that check stored values and a full-credit submission made through the real tools.

### Rejection cases by theme

| Theme | Examples |
|---|---|
| Blanket decisions | One status for every plan (A); accept or doubt every finding (B); call everything not assessable (C) |
| Invalid cohorts | Withheld or pilot libraries (A, A2); missing or extra tumors (B); duplicate or invented tumors (C) |
| Fabricated numbers | Each reported value made wrong, missing or NaN (B, 96 cases); invented intervals and overall means (C) |
| Source tampering | Edited samples, documents, questions or findings (all tasks) |
| Incorrect denominators | Contributions not weighted by population size; reference fraction pooled over cells (C) |
| Pseudoreplication | Cells as the experimental unit (all tasks) |
| Unsupported claims | Right label without evidence, relevant quantity or follow-up (C); decision that omits the decisive analysis (B) |
| Confounding | Estimators that absorb batch effects or answer another question (A, A2) |
| Stale reasoning | Task A's solution submitted to A2, and the reverse (A2) |
| Wrong cells | Shipped labels used as they are, or only partly corrected (C); a filter that leaves the artifact in place (B) |

## Harbor controls for the current versions

| Task | Reference solution | Empty run |
|---|---|---|
| A v2.0.0 | 1 | 0 |
| A2 v1.0.0 | 1 | 0 |
| B v3.0.0 | 1 | 0 |
| C v4.2.0 | 1 | 0 |

Every control ran on the same task version as the final results. Folders are listed in
[jobs_index.md](jobs_index.md).

## Checking that a result belongs to a task version

Harbor records two identifiers for a task:

| Identifier | Where | Caution |
|---|---|---|
| `task_checksum` | `result.json` | Includes local `__pycache__` files. A clean copy of B or C gives a different value |
| `task.digest` | `lock.json` | Same in a clean copy, unless Python cache files are left in `tasks/task_c` |

The current folders match the digests recorded by their final runs (for C, by its controls):

| Task | Digest (first 12) | In a clean copy |
|---|---|---|
| A v2.0.0 | `45d8f3826d4d` | same |
| A2 v1.0.0 | `390d7102ee71` | same |
| B v3.0.0 | `a1f7299009dd` | same |
| C v4.2.0 | `bc0535b58b18` | same |

Task C has its own `.gitignore`, and its digest picks up Python cache files. They were removed
before the v4.2.0 controls, but the digests of earlier Task C versions include them.

## Known gaps

- Some image packages are not pinned. Task B's agent image installs the latest AnnData, NumPy,
  pandas and SciPy at build time.
- Task B's accepted range rejected one valid filter; see
  [evaluation_results.md](evaluation_results.md#task-b-110).
- The accepted cell definitions were chosen by the task author. No outside expert has reviewed
  them.
- No grader judges the quality of written reasoning.
