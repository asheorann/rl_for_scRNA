# Development log

How the tasks reached their current versions. Scores are those recorded at the time. All dates
are December 2026.

## Task A: identifying what a design can answer

| Version | Date | Evidence | Outcome |
|---|---|---|---|
| Sandbox demo | 22 | `archived/jobs` | Checked the Harbor setup with a toy counter task |
| v1.0.0, first | 22 | Haiku 4.5 1/1, Opus 5 1/1 | Too easy to be informative |
| v1.0.0, revised | 23 | Opus 5 0/1, 0/1, then 1/1 and 4/10 on the last revision | The 4/10 was a grader mistake. The corrected grader gives 10/10 on the same submissions, so the task was too easy |
| v2.0.0 | 23 | Opus 5 4/10 (2/3, then 2/7) | Redesigned around estimability, with estimators graded algebraically |

The version number stayed at 1.0.0 through several revisions, so use the digest in `lock.json`
to tell them apart.

**A2** was added to check whether conclusions follow the evidence. It changes the release status
of one library and nothing else the agent sees.

## Task B: auditing pooled findings

| Version | Date | Evidence | Outcome |
|---|---|---|---|
| v2.0.0 | 23 | Opus 5 2/2 | Solved by both trials, then revised |
| v3.0.0 | 23 | Opus 5 pilot 0/2, final 1/10; Opus 5.6 1/2 | Current. F003 looks sound at mouse level but reflects contaminating cells |

A copy of v2.0.0 is kept outside this repository. Its digest matches the v2.0.0 jobs.

## Task C: checking inherited conclusions

| Version | Date | Evidence | Outcome |
|---|---|---|---|
| v1.0.0, v2.0.0 | 23 | No Harbor runs found | Early claim-assessment designs |
| v3.0.0 | 23 | Opus 5 2/2 | Statistical traps were spelled out in the documents and both runs avoided them |
| v4.0.0 | 23 | Opus 5 0/2 | Rebuilt as a research handover around flawed cell labels |
| v4.1.0 | 23 | Opus 5 2/2 | Added a filing rule, wider ranges and separate credit for design limits |
| v4.2.0 | 23 | Opus 5 0/10 | Current. Rewords the filing rule only |

**Why v4.0.0:** the shipped labels are wrong for thousands of cells. About 5,500 cells labelled
Cancer carry myeloid markers. Trusting the labels makes cancer cells look like the main source
of Il1b (63%). After relabelling, the average share is between 2% and 28%, depending on the
method.

**Why v4.1.0:** one v4.0.0 run found the problem but registered the original numbers with a
caveat, and no document said which to register. Three changes followed:

1. A general filing rule: register the best-supported analysis, and correct unreliable inputs.
2. Partial credit for design limits no longer depends on cell identity.
3. Wider accepted ranges, after new tests showed two reasonable relabelling methods being
   rejected.

**Why v4.2.0:** the v4.1.0 rule spoke of unreliable inputs and invalid results, which could prompt
an agent to look for one. It now reads: "What goes in is the analysis your conclusion rests on.
Anything else you tried can go in its method notes." The data, findings, answer key and grader
are unchanged.

Snapshots are on the local branches `task-c-claims-v2-snapshot`, `task-c-v3-snapshot`,
`task-c-v4-snapshot` and `task-c-v4-1-snapshot`. They have not been pushed.

## Corrections made during development

- Early Task C reference values described as raw counts were actually log-normalized. They were
  recomputed from the raw counts.
- Early notes said the cell labels came from `scripts/annotate_celltypes.py`. They came from a
  one-off marker script that was not saved.

## Older documents and scripts

| File | Status |
|---|---|
| `docs/history/task_a_grader_spec.md` | Describes the v1 Task A grader |
| `docs/history/data_feasibility.md` | First look at the dataset. Its cell-annotation section is out of date |
| `docs/audit_results.json`, `docs/pilot_*.json` | Output of the data ingestion checks |
| `scripts/build_task_a_fixture.py`, `scripts/compute_reference_values.py` | Replaced by `build_task_a.py` and `build_task_b.py` |
| `scripts/annotate_celltypes.py` | Not the source of the labels used in the tasks |
| `workspace/fixtures/task_a.json`, `workspace/fixtures/task_b.json` | Older than the versions in `tasks/` |
