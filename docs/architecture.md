# Architecture

## Containers

Each trial uses three containers, managed by Harbor.

| Container | Contents | Not included |
|---|---|---|
| `main` (agent) | Claude Code 2.1.356 and Python. NumPy in all tasks; AnnData, pandas and SciPy in B and C; scikit-learn in C | Answer key, grader, server files |
| `research` | MCP server, study fixture, literature and, in B and C, expression data | Answer key, grader |
| Verifier | Grader, answer key and initial state | The agent's files |

When the agent stops, Harbor collects `state.json` and `audit.jsonl` from `research` and runs
the verifier on them. In B and C, a shared volume lets the server hand over expression exports,
mounted read-only for the agent.

## Why it is built this way

- **MCP server for data:** the agent has to ask for what it needs, so the audit log shows which
  evidence it looked at. Together with the saved
  trajectory, this showed that 7 of 10 Task C trials never looked at a lineage marker gene.
- **Mutable registry:** research conclusions are recorded, revised and cited. Grading the final
  registry allows corrections and does not require a fixed sequence of steps.
- **Curated literature:** four short methodological summaries cover design, pseudoreplication,
  differential state and composition. They give agents an offline source and do not discuss the
  study's results.
- **Separate verifier:** the agent cannot read or influence the grader.

## Tools

| Tools | A, A2 | B | C |
|---|---|---|---|
| `get_study`, `list_samples`, `list_documents`, `get_document`, `search_literature`, `get_paper`, `list_analysis_plans`, `save_analysis_plan` | yes | yes | yes |
| `list_findings`, `get_finding`, `update_finding`, `get_dataset_schema`, `fetch_expression`, `register_analysis`, `get_analysis`, `list_analyses`, `register_recommendation` | | yes | yes |
| `register_characterization` | | | yes |

## Task-specific servers

`workspace/server.py` is the shared server. The copies in the tasks differ:

| Task | Compared with `workspace/server.py` |
|---|---|
| A, A2 | A separate, smaller server with its own plan format. The two are identical to each other |
| B | An earlier version, without the decomposition and characterization features added for Task C |
| C | Identical |

**Do not run `scripts/sync_workspace.sh` for A, A2 or B.** It would overwrite their servers and
fixtures. `workspace/fixtures/task_a.json` and `task_b.json` are also older than the versions in
the tasks.

The literature file is identical everywhere.

## Data

| Task | Data available to the agent |
|---|---|
| A, A2 | 20 library records: treatment, batch, cell count and animal linkage |
| B | Raw counts for 57,029 cells and 58 genes; all five treatment arms, 16 mice |
| C | Raw counts for 29,056 cells and 64 genes; the EC and EPC arms, 8 mice |

`total_counts` is each cell's total over the full transcriptome.

**Cell labels.** Each cell got the label with the highest mean log-normalized expression among
Cancer (Epcam, Krt8, Krt18), Myeloid (Itgam, Cd68, Ly6g, Ly6c1), Lymphoid (Cd3e, Cd8a, Cd4,
Cd19) and CAF (Col1a1, Acta2, Fap). Ties go to the first listed. Two kinds of error follow:

- Cells with none of these genes detected default to Cancer.
- Ly6c1 is also expressed by endothelial cells, which draws some of them into Myeloid.

## Grading rules

### Tasks A and A2

The grader and oracle are identical in both tasks. Each of four plans is worth 0.25 partial
credit. An estimator is a set of library weights. It is unbiased when its totals per treatment
match the question and its totals per batch cancel. This is checked algebraically, so any valid
set of weights passes.

| Plan | A | A2 |
|---|---|---|
| P01: EP vs E | conditional | **ready** |
| P02: entinostat x anti-PD-1 | blocked | blocked |
| P03: EPC vs EP | ready | ready |
| P04: synergy | conditional | **ready** |

A2 changes one field: library S009 (entinostat, batch B) is `released` instead of `withheld`. A
test confirms this is the only difference in the evidence.

### Task B

Each of three findings is worth one third.

| Finding | Expected result |
|---|---|
| F001 Tctex1d2 | Supported; advance |
| F002 Crem | Not supported or inconclusive; replicate or deprioritize |
| F003 Pls3 | Not supported or inconclusive, resting on a registered reanalysis that removes endothelial-like cells |

For F003, each mouse's value must fall within a range set by many defensible cell filters, and
no more than half of the original effect may remain.

### Task C

Four components are worth 0.25 each.

| Component | Requires |
|---|---|
| Accounting | Correct mouse-level decompositions for the cells chosen |
| Cell identity | Population sizes and expression shares consistent with the cells' markers |
| Measured claims | F002 to F005 judged correctly from the agent's own intervals. Needs the first two |
| Design limits | F001 and F006 recognized as not assessable, with evidence and follow-up. Needs accounting |

Accepted ranges cover the central 98% of 380 ways of relabelling the cells, plus a margin of
0.03. Using the shipped labels uncritically earns at most 0.5 partial credit and no strict reward.

## Rebuilding the fixtures

The packaged fixtures are enough to run the tasks. A rebuild uses these steps:

| Step | Command | Output |
|---|---|---|
| 1. Download and ingest | `python3 scripts/ingest_gse166321.py` | `GSE166321_raw.h5ad` (2.8 GB) |
| 2. Add pilot samples and metadata | `python3 scripts/ingest_pilot_samples.py` | `sample_metadata.csv` and a pilot file |
| 3. Label cells | **No saved script** | `GSE166321_annotated_simple.h5ad` (2.8 GB) |
| 4. Build A, then A2 | `python3 scripts/build_task_a.py`, `python3 scripts/build_task_a2.py` | Task fixtures and answer keys |
| 5. Build B | `python3 scripts/build_task_b.py` | Task fixture and answer key |
| 6. Build C | `python3 scripts/build_task_c.py`, then `scripts/sync_workspace.sh task_c` | Task fixture and answer key |
| 7. Check C | `python3 scripts/verify_task_c.py` | Independent comparison with the source |

- **Step 3 is a gap.** The labels came from a one-off script. `scripts/annotate_celltypes.py` is
  a different, clustering-based method and did **not** produce them. The rule above is recorded
  in `tasks/task_c/provenance.json`, but a rebuild from it has not been tested.
- Step 2 needs the pilot files from GEO's `GSE166321_RAW.tar` unpacked into
  `data/raw/pilot_samples` first. No script does this.
- Steps 4 to 6 overwrite files under `tasks/`. Work on a copy if evaluations are running.
- Steps 1 and 2 were not rerun for this review. Task C's build was repeated during development
  and gave identical files on the same machine. A2's build is covered by a local test.
