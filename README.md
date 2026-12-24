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

## Environment setup

Each trial runs in fresh containers managed by Harbor.

```mermaid
flowchart LR
    A[Agent container<br/>Claude Code + Python] <-->|MCP tools| R[Research server]
    D[(Study records<br/>Papers<br/>Expression counts)] --> R
    R <--> S[(Registry)]
    S -->|after the run| V[Separate grader]
    K[(Answer key)] --> V
    V --> W[Reward 0 or 1<br/>+ partial score]
```

| Container | Holds | Why it is separate |
|---|---|---|
| **Agent** | Claude Code and Python for analysis | It has no answer key, grader or direct access to the registry |
| **Research server** | Study records, papers, expression data and the registry | The agent can only reach these through tools, so every action is logged |
| **Grader** | Answer key and scoring code | It starts after the agent stops and reads only the saved registry |

- **Same start every time:** the server loads the same files at the start of each trial.
- **Real analysis:** in B and C the agent exports cell-level counts and writes its own code. The export
  folder is read-only for the agent.
- **Offline papers:** four short methods summaries replace web search. This keeps trials comparable
  and avoids pointing the agent to the published study.

## Tool design

The tools copy what a research platform would offer: look things up, get data, file conclusions.

| Group | Tools | Tasks |
|---|---|---|
| Read the records | `get_study`, `list_samples`, `list_documents`, `get_document` | All |
| Search papers | `search_literature`, `get_paper` | All |
| Analysis plans | `list_analysis_plans`, `save_analysis_plan` | All |
| Get data | `get_dataset_schema`, `fetch_expression` | B, C |
| Findings and analyses | `list_findings`, `get_finding`, `update_finding`, `register_analysis`, `get_analysis`, `list_analyses` | B, C |
| Final conclusions | `register_recommendation` | B, C |
| | `register_characterization` | C |

- **No hints.** No tool is named after a problem or checks for one. Something like `detect_confounding`
  would do the reasoning for the agent.
- **Raw data, not summaries.** `fetch_expression` returns individual cells. The agent has to decide what
  to average, over which cells, and what counts as a replicate.
- **Tools check form, not science.** They reject unknown IDs and malformed entries, but accept a wrong
  conclusion. Judging it is the grader's job.
- **Mistakes can be fixed.** The agent can revise its work, and only the final version is graded.

Details: [docs/architecture.md](docs/architecture.md).

## Grading scheme

The grader reads only what the agent filed in the registry. It is plain code, with no LLM judge, so the
same submission always gets the same score.

- **Reward (0 or 1):** 1 only if every required part is correct. This is the score in the results.
- **Partial score (0 to 1):** the share of parts that are fully correct. It is saved separately and
  shows how far a failed trial got.
- **Integrity gate:** changing the study records, documents or original findings sets both to 0.

| Task | Parts, equally weighted | What a part needs | Score if the agent misses the key problem |
|---|---|---|---|
| **A, A2** | 4 proposals | Right status, and either valid library weights or a request for data that would settle it | 0.75 in A; A2 has no hidden problem |
| **B** | 3 findings | Correct mouse-level numbers, right decision, and a recommendation that cites the deciding analysis | 0.67 |
| **C** | Calculations, cell identity, measured claims, design limits | Numbers that add up, cell groups that match their marker genes, and conclusions that follow from both | 0.50 |

**How answers are checked**

- **Numbers:** compared with the data, or recomputed from the agent's own per-mouse values.
- **More than one right answer:** Task A accepts any set of weights that gives an unbiased estimate.
  Tasks B and C accept ranges built from many reasonable ways of choosing the cells.
- **Evidence:** in B and C, a correct conclusion without the analysis behind it does not count.
- **Route:** the steps the agent took are logged but never scored.

## Adversarial testing

A grader can fail by rewarding a bad answer or by rejecting a good one. Both were tested by
scoring flawed and valid submissions written for this purpose.

**Bad answers that must not pass**

| Attack | What it tries | Tasks |
|---|---|---|
| Blanket answers | Approve everything, doubt everything, or call everything unanswerable | A, B, C |
| Right label, no evidence | Guess the conclusion and skip the analysis | B, C |
| Made-up numbers | Invented, missing or placeholder statistics | B, C |
| Wrong replicates | Count cells as independent samples instead of mice | All |
| Wrong samples | Use withheld, missing, duplicate or invented samples | All |
| Confounded comparison | Use weights that mix a batch effect into the answer | A, A2 |
| Trusting the label | Analyze the mislabelled cells correctly, or fix only some of them | B, C |
| Stale answer | Submit Task A's solution to A2, or the reverse | A2 |
| Tampering | Edit the records or the question instead of answering it | All |

**Good answers that must pass:** other valid estimators, other ways of identifying cells, reversed
comparisons, rounded values and equivalent units.

| | A | A2 | B | C |
|---|---|---|---|---|
| Bad answers rejected | 32 | 25 | 114 | 75 |
| Good alternatives accepted | 15 | 8 | 11 | 17 |
| Reference solution scores 1 in Harbor | yes | yes | yes | yes |
| Empty run scores 0 in Harbor | yes | yes | yes | yes |

In Task B, 96 of the 114 corrupt one reported number at a time.

**What this does not cover.** Failed model runs were also read by hand, which is how the Task B near
miss was found: a good answer that these tests had not anticipated. The graders also do not judge
written explanations, so a correct submission with a poor explanation still passes.

Every category and count: [docs/verification.md](docs/verification.md).

### A grader mistake found by reading failed runs

The first ten-trial run of Task A scored 4/10, inside the target range. Reading the six failures showed
that the model was right and the grader was wrong. The group's document let a blocked plan keep
existing library records, but the grader failed plans that did.

| Same ten submissions | Passed |
|---|---|
| Original grader | 4/10 |
| Corrected grader | **10/10** |

So the task was too easy, and the 4/10 said nothing about the model. Task A was redesigned around a
harder question. The 4/10 in the results above is from that new version, where all six failures are the
same scientific mistake.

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

**Rerun the adversarial tests.** Run one task at a time. One Task A test skips without the full
dataset.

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
