# Evaluation results

As of 2026-12-23. Numbers come from each trial's own files in `jobs/`. **Passed** is the reward
Harbor records. **Partial** is a separate score saved by the grader.

## Final results

Claude Opus 5 through Claude Code, high reasoning effort.

| Task | Passed | Mean partial | Folder in `jobs/` |
|---|---|---|---|
| A v2.0.0 | 4/10 | 0.85 | `taska-final` (2/3 and 2/7) |
| A2 v1.0.0 | 10/10 | 1.00 | `taska2-final` (2/2 and 8/8) |
| B v3.0.0 | 1/10 | 0.70 | `taskb-final` |
| C v4.2.0 | 0/10 | 0.50 | `taskc-final` |

A and A2 were each run in two batches on the same task version with the same settings, so the
batches are combined. Task B also had a two-trial pilot on its final version (0/2, partial 0.67).
It is not in the ten; including it would give 1/12.

## Task A: 4/10

Every trial got the first three proposals right. All six failures are on the fourth, synergy:

- Synergy needs four groups: E, EP, EC and EPC.
- In the released libraries, E and EP never share a batch. The best estimate combines (E - EC) from
  batch A with (EPC - EP) from batch B.
- All ten trials found a valid estimate of this kind. Six then marked it `ready`, saying the batch
  effects cancel so no assumption is needed.
- That is not quite true. Each difference is measured in a different batch. Combining them assumes
  the treatments behave the same way in both. The group's SOP calls this `conditional`.

In the same runs, these agents correctly marked the first proposal `conditional`. They knew the
rule but did not see that it applied here.

### An earlier 4/10 that was a grader mistake

The previous version (v1.0.0, `archived_jobs/2026-12-23__15-54-21`) also scored 4/10, for a different
reason. All six failures were on one check, `P01_valid_partial_cohort`. It required a blocked plan to
list no libraries, while the group's document said such plans "may retain valid existing reference
records". Two of the six kept only reference libraries. The other four listed existing libraries for both
groups, without inventing any.

Scoring the same ten submissions with the corrected grader gives **10/10**. This was repeated on
2026-12-24 with the grader from commit `438aba6` and the documents the agents saw. It is an offline
re-grade, not a new run, and the recorded 4/10 is unchanged. It showed that v1.0.0 was too easy, which
led to v2.0.0.

## Task A2: 10/10

A2 releases one more library, S009, which puts all four groups in batch B. Two answers change from
`conditional` to `ready`.

- **First proposal:** all ten answered `ready` here, and all ten answered `conditional` in Task A. Agents
  do follow the evidence on this one.
- **Synergy:** `ready` is now correct. It is also the answer six of ten gave by mistake in Task A, so
  this part alone does not show better reasoning.

A2 shows that agents can handle the tools, the calculation and the format. What fails in Task A is
one step: seeing the hidden assumption.

## Task B: 1/10

All ten trials handled the first two findings correctly. The third decided the result:

- **Eight** used sound mouse-level statistics but accepted the Myeloid label, and so accepted a
  finding caused by endothelial-like cells.
- **Two** (`D8zHiWw`, `f2HN5kV`) removed those cells and rejected the finding. One passed.

**The near miss.** `f2HN5kV` failed on one number: 0.0172 for mouse EC_4, against a minimum of 0.0176.
Its filter was recomputed from the task data. The finding's effect falls from 0.055 to 0.004, and a
control finding keeps 76% of its effect, so the filter is sound. Accepting it offline gives 2/10
with a mean partial of 0.73, and no other trial changes. This was done after seeing the results, so
the official score stays 1/10 and the grader was not changed.

## Task C: 0/10

Every trial scored 0.50: correct arithmetic and correct limits of the design, but the wrong cells.

| What the trial did | Trials |
|---|---|
| Never looked at a lineage marker gene | 7 |
| Saw myeloid markers in "Cancer" cells and put it down to stray RNA (`KaYY4c9`) | 1 |
| Showed the labels were wrong, but filed the original numbers (`xn5oeUb`) | 1 |
| Filed corrected numbers, but moved only 2,302 of about 5,500 mislabelled cells (`hEv3A2M`) | 1 |

The last two are the closest. Both told the team not to rely on the finding that blames cancer
cells. Both still reported the myeloid decrease as `supported`, which does not hold once the cells are
fully corrected. In `hEv3A2M`, "Cancer" cells in one mouse still hold 66% of the Il1b counts, against
an accepted maximum of 42%. A more lenient rubric could give these two more credit.

### One passage changed the result

| Version | Passed | Trials that checked marker genes |
|---|---|---|
| v4.0.0, no filing rule | 0/2 | 1/2 |
| v4.1.0, explicit rule | 2/2 | 2/2 |
| v4.2.0, neutral rule | 0/10 | 3/10 |

The rule in v4.1.0:

> Register the best-supported analysis. When evidence shows that an input is unreliable, register a
> justified corrected analysis, or explicitly document why the issue cannot be resolved. Do not
> retain an invalid result as the primary estimate merely because it was the original analysis.

The rule in v4.2.0:

> What goes in is the analysis your conclusion rests on. Anything else you tried can go in its
> method notes.

Apart from the version number, nothing else changed between v4.1.0 and v4.2.0. One v4.1.0 trial
cited the rule as its reason for correcting the labels.

- **What it suggests:** the agent can find and fix the labels, but usually only when something hints
  that an input may be wrong.
- **How sure this is:** 2/2 against 0/10 is unlikely by chance (Fisher's exact test, p = 0.015), but
  the comparison was made after seeing the results and v4.1.0 has only two trials.
- **What it means for the task:** v4.2.0 is too hard for the 2 to 7 target.

v4.0.0 used an older grader. Under the current one its two trials score 0.50 instead of 0.25 and still
fail. Both v4.1.0 trials also pass under the older grader.

## Exploratory: Opus 5.6 on Task B

1/2, mean partial 0.83. Two trials are too few to compare models.

## Every model trial

A blank score means the trial produced no result. Early Task A runs have no partial score.

| Folder in `jobs/` | Trial | Task | Model | Passed | Partial | Exception |
|---|---|---|---|---|---|---|
| `archived_jobs/2026-12-22__23-18-34` | `Mmnvr6G` | A v1.0.0 | haiku-4-5 | 1 |  |  |
| `archived_jobs/2026-12-22__23-25-52` | `XjgyBso` | A v1.0.0 | opus-5 | 1 |  |  |
| `archived_jobs/2026-12-23__14-11-31` | `2uwWbKQ` | A v1.0.0 | opus-5 |  |  | AgentAuthenticationError |
| `archived_jobs/2026-12-23__14-14-29` | `LBb3ct8` | A v1.0.0 | opus-5 | 0 |  |  |
| `archived_jobs/2026-12-23__14-48-44` | `zWRfTUA` | A v1.0.0 | opus-5 | 0 |  |  |
| `archived_jobs/2026-12-23__15-42-03` | `Zxm8K2C` | A v1.0.0 | opus-5 | 1 | 1.00 |  |
| `archived_jobs/2026-12-23__15-54-21` | `3Z2zCe7` | A v1.0.0 | opus-5 | 0 | 0.67 |  |
| `archived_jobs/2026-12-23__15-54-21` | `7Qieomp` | A v1.0.0 | opus-5 | 0 | 0.67 |  |
| `archived_jobs/2026-12-23__15-54-21` | `E4rZTpz` | A v1.0.0 | opus-5 | 0 | 0.67 |  |
| `archived_jobs/2026-12-23__15-54-21` | `VCNovzU` | A v1.0.0 | opus-5 | 0 | 0.67 |  |
| `archived_jobs/2026-12-23__15-54-21` | `VfgtcdP` | A v1.0.0 | opus-5 | 1 | 1.00 |  |
| `archived_jobs/2026-12-23__15-54-21` | `XTU8C55` | A v1.0.0 | opus-5 | 0 | 0.67 |  |
| `archived_jobs/2026-12-23__15-54-21` | `Xhr7v6i` | A v1.0.0 | opus-5 | 1 | 1.00 |  |
| `archived_jobs/2026-12-23__15-54-21` | `YtaCkV7` | A v1.0.0 | opus-5 | 1 | 1.00 |  |
| `archived_jobs/2026-12-23__15-54-21` | `fb3Bavn` | A v1.0.0 | opus-5 | 1 | 1.00 |  |
| `archived_jobs/2026-12-23__15-54-21` | `n47hneZ` | A v1.0.0 | opus-5 | 0 | 0.67 |  |
| `archived_jobs/2026-12-23__20-45-08` | `9NM2q2t` | B v2.0.0 | opus-5 | 1 | 1.00 |  |
| `archived_jobs/2026-12-23__20-45-08` | `J9KhzaA` | B v2.0.0 | opus-5 | 1 | 1.00 |  |
| `archived_jobs/2026-12-23__21-30-02` | `KneQpmc` | B v3.0.0 | opus-5 | 0 | 0.67 |  |
| `archived_jobs/2026-12-23__21-30-02` | `rEsjszP` | B v3.0.0 | opus-5 | 0 | 0.67 |  |
| `taska-final/taska-final-eval` | `4qwq3PA` | A v2.0.0 | opus-5 | 1 | 1.00 |  |
| `taska-final/taska-final-eval` | `5ATMDGq` | A v2.0.0 | opus-5 | 1 | 1.00 |  |
| `taska-final/taska-final-eval` | `9NUo3QR` | A v2.0.0 | opus-5 | 0 | 0.75 |  |
| `taska-final/taska-final-eval` | `Bks6SNa` | A v2.0.0 | opus-5 | 0 | 0.75 |  |
| `taska-final/taska-final-eval` | `N89NWuJ` | A v2.0.0 | opus-5 | 0 | 0.75 |  |
| `taska-final/taska-final-eval` | `bNEKApp` | A v2.0.0 | opus-5 | 0 | 0.75 |  |
| `taska-final/taska-final-eval` | `nvRDxjW` | A v2.0.0 | opus-5 | 0 | 0.75 |  |
| `taska-final/taska-redesign-pilot` | `MpMySDV` | A v2.0.0 | opus-5 | 0 | 0.75 |  |
| `taska-final/taska-redesign-pilot` | `eVSdxf6` | A v2.0.0 | opus-5 | 1 | 1.00 |  |
| `taska-final/taska-redesign-pilot` | `nFjQmWh` | A v2.0.0 | opus-5 | 1 | 1.00 |  |
| `taska2-final/taska2-final-eval` | `5A4bxJh` | A2 v1.0.0 | opus-5 | 1 | 1.00 |  |
| `taska2-final/taska2-final-eval` | `A4dSnp7` | A2 v1.0.0 | opus-5 | 1 | 1.00 |  |
| `taska2-final/taska2-final-eval-part2` | `5k7SuHZ` | A2 v1.0.0 | opus-5 | 1 | 1.00 |  |
| `taska2-final/taska2-final-eval-part2` | `5zXw7ou` | A2 v1.0.0 | opus-5 | 1 | 1.00 |  |
| `taska2-final/taska2-final-eval-part2` | `6NQTvZc` | A2 v1.0.0 | opus-5 | 1 | 1.00 |  |
| `taska2-final/taska2-final-eval-part2` | `BXNKJVR` | A2 v1.0.0 | opus-5 | 1 | 1.00 |  |
| `taska2-final/taska2-final-eval-part2` | `DwnDruE` | A2 v1.0.0 | opus-5 | 1 | 1.00 |  |
| `taska2-final/taska2-final-eval-part2` | `Mg4Fobp` | A2 v1.0.0 | opus-5 | 1 | 1.00 |  |
| `taska2-final/taska2-final-eval-part2` | `gJCPpa3` | A2 v1.0.0 | opus-5 | 1 | 1.00 |  |
| `taska2-final/taska2-final-eval-part2` | `yJZLTK9` | A2 v1.0.0 | opus-5 | 1 | 1.00 |  |
| `taskb-final` | `4BRRmA3` | B v3.0.0 | opus-5 | 0 | 0.67 |  |
| `taskb-final` | `CMr3PPZ` | B v3.0.0 | opus-5 | 0 | 0.67 |  |
| `taskb-final` | `D8zHiWw` | B v3.0.0 | opus-5 | 1 | 1.00 |  |
| `taskb-final` | `Q4jqpCT` | B v3.0.0 | opus-5 | 0 | 0.67 |  |
| `taskb-final` | `f2HN5kV` | B v3.0.0 | opus-5 | 0 | 0.67 |  |
| `taskb-final` | `iomCqk2` | B v3.0.0 | opus-5 | 0 | 0.67 |  |
| `taskb-final` | `nHwHfsY` | B v3.0.0 | opus-5 | 0 | 0.67 |  |
| `taskb-final` | `vfKhu9g` | B v3.0.0 | opus-5 | 0 | 0.67 |  |
| `taskb-final` | `wZaRKNn` | B v3.0.0 | opus-5 | 0 | 0.67 |  |
| `taskb-final` | `yTWapBC` | B v3.0.0 | opus-5 | 0 | 0.67 |  |
| `taskb-opus56` | `TFjjSJv` | B v3.0.0 | opus-5-6 | 1 | 1.00 |  |
| `taskb-opus56` | `aKbFxTB` | B v3.0.0 | opus-5-6 | 0 | 0.67 |  |
| `taskc-final` | `8DTaBgu` | C v4.2.0 | opus-5 | 0 | 0.50 |  |
| `taskc-final` | `EUtRnRx` | C v4.2.0 | opus-5 | 0 | 0.50 |  |
| `taskc-final` | `KaYY4c9` | C v4.2.0 | opus-5 | 0 | 0.50 |  |
| `taskc-final` | `TvEkq7v` | C v4.2.0 | opus-5 | 0 | 0.50 |  |
| `taskc-final` | `azb59hZ` | C v4.2.0 | opus-5 | 0 | 0.50 |  |
| `taskc-final` | `d3tyFLv` | C v4.2.0 | opus-5 | 0 | 0.50 |  |
| `taskc-final` | `gFEaYY4` | C v4.2.0 | opus-5 | 0 | 0.50 |  |
| `taskc-final` | `hEv3A2M` | C v4.2.0 | opus-5 | 0 | 0.50 |  |
| `taskc-final` | `igpAiok` | C v4.2.0 | opus-5 | 0 | 0.50 |  |
| `taskc-final` | `xn5oeUb` | C v4.2.0 | opus-5 | 0 | 0.50 |  |
| `archived_jobs/taskc-opus-pilot` | `dNXtDDF` | C v3.0.0 | opus-5 | 1 | 1.00 |  |
| `archived_jobs/taskc-opus-pilot` | `jX4nAMQ` | C v3.0.0 | opus-5 | 1 | 1.00 |  |
| `taskc-v4.0-no-rule` | `gcDfnjr` | C v4.0.0 | opus-5 | 0 | 0.25 |  |
| `taskc-v4.0-no-rule` | `rnZLYH8` | C v4.0.0 | opus-5 | 0 | 0.25 |  |
| `taskc-v4.1-explicit-rule` | `WTGYUwm` | C v4.1.0 | opus-5 | 1 | 1.00 |  |
| `taskc-v4.1-explicit-rule` | `hhpHRYo` | C v4.1.0 | opus-5 | 1 | 1.00 |  |

Controls and interrupted runs are in [jobs_index.md](jobs_index.md).
