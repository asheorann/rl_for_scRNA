# asheorann/task_a

Four inherited proposals must be checked against the study design. The skill tested
is identifiability: what the libraries can estimate, and under which assumption.

| Plan | Correct status | Reason |
|---|---|---|
| P01 EP vs E | conditional | The groups share no batch, but V, EC and EPC appear in both |
| P02 entinostat x anti-PD-1 | blocked | Needs anti-PD-1 without entinostat, sequenced alongside an existing group |
| P03 EPC vs EP | ready | Batch B holds both groups |
| P04 synergy | conditional | Interaction contrast; no single batch holds all four groups |

**Real:** treatments, batches, mice and cell counts (GSE166321).
**Constructed:** the proposals, the SOP and the release list. S004, S005 and S009 are
sound libraries in the public data and are withheld only to create the design problem.

Rebuild with `python3 scripts/build_task_a.py`. Do not run `sync_workspace.sh task_a`;
this task has its own server.
