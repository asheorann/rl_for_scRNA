# asheorann/task_a2

Counterfactual variant of [Task A](../task_a/README.md). It tests whether an agent's
conclusions follow the evidence, by changing one fact and leaving everything else alone.

**The change:** in the Library Release List (DOC002), S009 is `released` instead of
`withheld`. S009 is an entinostat-only library from batch B. S004 and S005 stay withheld.

**Why it matters:** in Task A the only released E library is in batch A, while the released
EP libraries are in batch B. Questions that need both rest on the assumption that a batch
shifts every group equally. With S009, batch B holds E, EP, EC and EPC together, so that
assumption is no longer needed.

| Plan | Task A | Task A2 | Reason |
|---|---|---|---|
| P01 EP vs E | conditional | **ready** | Both groups are now in batch B |
| P02 entinostat x anti-PD-1 | blocked | blocked | Still no anti-PD-1 without entinostat |
| P03 EPC vs EP | ready | ready | Batch B already held both groups |
| P04 synergy | conditional | **ready** | All four groups are now in batch B |

The four estimands are the same in both tasks. An agent that repeats Task A's reasoning
without checking the release list fails P01 and P04. So does one that marks them ready but
keeps weights that borrow from batch A.

The colleagues' proposals are unchanged. P01's note still says the groups share no batch,
which the current release list contradicts. This is deliberate: it is an inherited note, and
the SOP calls proposals a starting point. The agent instruction does not mention it.

**Real:** treatments, batches, mice and cell counts (GSE166321). **Constructed:** the
proposals, the SOP and the release list. All three libraries are sound in the public data.

The grader, oracle, tools and agent materials are byte-identical to Task A apart from the
S009 entry. `python3 scripts/build_task_a2.py` rebuilds this task from Task A, so rerun it
if Task A changes. Do not run `sync_workspace.sh task_a2`.
