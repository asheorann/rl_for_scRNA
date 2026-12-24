# Research-agent environment for scRNA-seq

An environment where an LLM agent works as a scientist joining a single-cell RNA sequencing
project. It reads the group's records, analyzes real expression data, and files its conclusions in
a research registry. A separate grader then scores what it filed.

The tasks test scientific judgment: noticing when a design cannot answer a question, or when an
inherited label or finding is wrong.

- **Real:** expression counts, treatments, batches and mice from GSE166321, a mouse HER2+ breast
  tumor study of entinostat with checkpoint inhibitors.
- **Derived:** cell-type labels, from a simple marker rule written for this project.
- **Constructed:** the proposals, preliminary findings, group documents and library release list.

## Tasks

| Task | What the agent must do | What it must notice |
|---|---|---|
| **A** | Decide which of four proposed analyses the available libraries can support | One answer depends on an unstated assumption about sequencing batches |
| **A2** | The same, with one more library released | Two answers change. This is a control for Task A |
| **B** | Decide which of three findings should go to validation | One finding is caused by endothelial-like cells labelled as myeloid |
| **C** | Take over a colleague's project and decide which of six findings hold up | Thousands of cells carry the wrong cell-type label |

## Results

Claude Opus 5, high reasoning effort, ten trials per task.

| Task | Passed | Mean partial score | What went wrong |
|---|---|---|---|
| **A** v2.0.0 | **4/10** | 0.85 | All 6 failures: said the synergy analysis needs no batch assumption |
| **A2** v1.0.0 | **10/10** | 1.00 | Nothing |
| **B** v3.0.0 | **1/10** | 0.70 | 8 accepted the mislabelled finding; 1 was a near miss |
| **C** v4.2.0 | **0/10** | 0.50 | 7 never checked the labels; 3 checked but did not fully correct them |

No trial in these runs crashed or timed out. The brief asks for 2 to 7 passes out of 10, and
**only Task A lands in that range**.

**Why A is mixed and A2 is not.** Synergy compares four treatment groups. In Task A no single
sequencing batch has all four, so the answer holds only if treatments behave the same way in both
batches. Six trials claimed that no assumption was needed. In A2 one batch has all four groups, so
that claim is correct. A second question also changes from `conditional` to `ready`, and agents got it
right ten out of ten times in both tasks, so they do read the evidence.

**Why C went from 2/2 to 0/10.** The previous version (v4.1.0) passed both of its trials. The only
content change was one passage in the group's filing notes:

| Version | Filing note | Passed | Checked marker genes |
|---|---|---|---|
| v4.1.0 | "...When evidence shows that an input is unreliable, register a justified corrected analysis..." | 2/2 | 2/2 |
| v4.2.0 | "What goes in is the analysis your conclusion rests on..." | 0/10 | 3/10 |

The data, findings, grader and answer key are identical. The old note never mentioned cell labels,
but it told the agent that inputs can be wrong. Without it, most trials took the labels as given.
The skill is there, but it is rarely used unprompted. Two trials is a small sample for v4.1.0, so the
size of the effect is uncertain.

**Task B near miss.** One failed trial used a sound cell filter and missed a numerical limit by
0.0004. Accepting it offline gives 2/10. The official result stays 1/10.

More detail, pilots and an exploratory Opus 5.6 run: [docs/evaluation_results.md](docs/evaluation_results.md).

## How it works

```mermaid
flowchart LR
    A[Agent container<br/>Claude Code + Python] <-->|MCP tools| R[Research server]
    D[(Study records<br/>Papers<br/>Expression counts)] --> R
    R <--> S[(Registry)]
    S -->|after the run| V[Separate grader]
    K[(Answer key)] --> V
    V --> W[Reward 0 or 1<br/>+ partial score]
```

- **Tools:** 8 in A and A2, 17 in B, 18 in C. They return data and save records. They never say
  whether a conclusion is right.
- **State:** every trial starts from the same files in fresh containers.
- **Grading:** code only, no LLM judge. It checks the filed conclusions and recomputes the numbers
  behind them. The route the agent took does not matter.
- **Reward:** 1 only if everything required is correct. A partial score is saved separately.

Details: [docs/architecture.md](docs/architecture.md).

## Is a failure the model's fault?

| Check | A | A2 | B | C |
|---|---|---|---|---|
| Reference solution scores 1 in Harbor | yes | yes | yes | yes |
| Doing nothing scores 0 in Harbor | yes | yes | yes | yes |
| Local tests passed | 76* | 75 | 146 | 109 |
| Flawed answers the grader must reject | 32 | 25 | 114 | 75 |
| Valid alternatives it must accept | 15 | 8 | 11 | 17 |

\* One of these is skipped in a fresh clone, because it needs the full dataset.

Failed runs were also read by hand, which is how the Task B near miss was found.
Details: [docs/verification.md](docs/verification.md).

## Run it

You need Docker, [uv](https://docs.astral.sh/uv/) and Harbor 0.31.0
(`uv tool install harbor==0.31.0`). The task data is included in the repository.

**Run a model on a task.** This is the single entry point. Choose the task with `-p`, the model
with `-m` and the number of trials with `-k`. It uses paid API calls: ten trials cost $7 to $22.

```bash
export ANTHROPIC_API_KEY=...      # or CLAUDE_CODE_OAUTH_TOKEN
harbor run -p tasks/task_a -a claude-code -m anthropic/claude-opus-5 \
  --ak skip_install=true --ak reasoning_effort=high \
  --ae CLAUDE_CODE_DISABLE_EXPERIMENTAL_BETAS=1 -k 10 -n 2 --job-name my-run
```

Results go to `jobs/my-run/`. In each trial, `verifier/reward.txt` holds the score,
`verifier/criteria.json` shows what passed, and `agent/trajectory.json` holds the full run.

**Check a task for free.** The reference should score 1 and the empty run 0.

```bash
harbor run -p tasks/task_a -a oracle
harbor run -p tasks/task_a -a nop
```

**Test the graders.** Run one task at a time.

```bash
uv venv --python 3.10 .venv && uv pip install -p .venv -r requirements.txt
export PYTHONDONTWRITEBYTECODE=1
.venv/bin/python -m pytest -p no:cacheprovider tasks/task_a/tests/test_grader.py
```

Do not run `scripts/sync_workspace.sh` on A, A2 or B. It would replace their servers with a
different version.

## Repository structure

```text
tasks/task_a, task_a2, task_b, task_c
  instruction.md       prompt given to the agent
  environment/         containers, research server and data
  solution/solve.sh    reference solution
  tests/               grader, answer key and grader tests
workspace/             shared research server and its tests
scripts/               data download and task builders
docs/                  supporting documents
jobs/                  raw runs
  taska-final, taska2-final, taskb-final, taskc-final    the results above
  taskb-opus56                                           exploratory Opus 5.6 run
  taskc-v4.0-no-rule, taskc-v4.1-explicit-rule           earlier Task C versions
  archived_jobs                                          controls and older pilots
archived/              first test of the Harbor setup
```

| Document | Contents |
|---|---|
| [evaluation_results.md](docs/evaluation_results.md) | Failure analysis and every trial |
| [verification.md](docs/verification.md) | Grader tests and control runs |
| [architecture.md](docs/architecture.md) | Containers, tools, grading rules, rebuilding data |
| [development_log.md](docs/development_log.md) | How each task changed and why |
| [jobs_index.md](docs/jobs_index.md) | What each folder in `jobs/` is |

## Limitations

- **Difficulty:** B, C and A2 fall outside the target range.
- **Small samples:** ten trials per task, and four mice per group in B and C.
- **Cell labels:** no expert annotation exists. Accepted answers are ranges built from many
  reasonable labelling methods, and a valid one can still fall outside.
- **Gene choice:** genes were picked from the same data they are tested on. The findings are test
  cases, not discoveries.
- **Written reasoning is not graded,** only the filed decisions, numbers and citations.
- **Internet access** is forbidden in the prompt but not blocked by the containers.
- **Label script:** the script that made the cell labels was not saved. The rule is documented, and
  the tasks run without it.
