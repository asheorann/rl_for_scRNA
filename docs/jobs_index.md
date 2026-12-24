# Job index

What each run in `jobs/` is, as of 2026-12-23. In `archived_jobs`, the
`taskc-*-v4-final` controls are for v4.0.0, not the final version. The digest identifies the exact task
version and comes from each trial's `lock.json`.

## Final results

| Folder in `jobs/` | Task | Model or control | Passed | Note | Task digest |
|---|---|---|---|---|---|
| `taska-final/taska-final-eval` | task_a v2.0.0 | claude-opus-5 | 2/7, partial 0.82 | Seven of the ten final Task A trials | `45d8f3826d4d` |
| `taska-final/taska-redesign-pilot` | task_a v2.0.0 | claude-opus-5 | 2/3, partial 0.92 | First three of the ten final Task A trials | `45d8f3826d4d` |
| `taska2-final/taska2-final-eval` | task_a2 v1.0.0 | claude-opus-5 | 2/2, partial 1.00 | First two of the ten final A2 trials | `390d7102ee71` |
| `taska2-final/taska2-final-eval-part2` | task_a2 v1.0.0 | claude-opus-5 | 8/8, partial 1.00 | Remaining eight final A2 trials | `390d7102ee71` |
| `taskb-final` | task_b v3.0.0 | claude-opus-5 | 1/10, partial 0.70 | Final Task B run | `a1f7299009dd` |
| `taskc-final` | task_c v4.2.0 | claude-opus-5 | 0/10, partial 0.50 | Final Task C run | `bc0535b58b18` |

## Controls for the current versions

| Folder in `jobs/` | Task | Model or control | Passed | Note | Task digest |
|---|---|---|---|---|---|
| `2026-12-23__23-57-31` | task_a v2.0.0 | oracle | 1/1, partial 1.00 | Reference solution | `45d8f3826d4d` |
| `2026-12-23__23-57-44` | task_a v2.0.0 | nop | 0/1, partial 0.00 | Empty run | `45d8f3826d4d` |
| `2026-12-23__23-58-04` | task_b v3.0.0 | nop | 0/1, partial 0.00 | Empty run | `a1f7299009dd` |
| `2026-12-23__23-20-26` | task_a2 v1.0.0 | nop | 0/1, partial 0.00 | Empty run | `390d7102ee71` |
| `archived_jobs/2026-12-23__21-41-08` | task_b v3.0.0 | oracle | 1/1, partial 1.00 | Reference solution | `a1f7299009dd` |
| `archived_jobs/2026-12-23__23-15-51` | task_a2 v1.0.0 | oracle | 1/1, partial 1.00 | Reference solution | `390d7102ee71` |
| `archived_jobs/taskc-nop-v4-2` | task_c v4.2.0 | nop | 0/1, partial 0.00 | Empty run | `bc0535b58b18` |
| `archived_jobs/taskc-oracle-v4-2` | task_c v4.2.0 | oracle | 1/1, partial 1.00 | Reference solution | `bc0535b58b18` |

## Other runs

| Folder in `jobs/` | Task | Model or control | Passed | Note | Task digest |
|---|---|---|---|---|---|
| `archived_jobs/2026-12-22__23-11-07` | task_a v1.0.0 | oracle | 1/1 | Control on an older version | `0e466b95c3ba` |
| `archived_jobs/2026-12-22__23-16-33` | task_a v1.0.0 | nop | 0/1 | Control on an older version | `0e466b95c3ba` |
| `archived_jobs/2026-12-22__23-18-34` | task_a v1.0.0 | claude-haiku-4-5 | 1/1 | Pilot on an older version | `0e466b95c3ba` |
| `archived_jobs/2026-12-22__23-25-52` | task_a v1.0.0 | claude-opus-5 | 1/1 | Pilot on an older version | `0e466b95c3ba` |
| `archived_jobs/2026-12-23__14-05-17` | task_a v1.0.0 | oracle | 1/1 | Control on an older version | `63bccf3d95a3` |
| `archived_jobs/2026-12-23__14-09-14` | task_a v1.0.0 | nop | 0/1 | Control on an older version | `63bccf3d95a3` |
| `archived_jobs/2026-12-23__14-14-29` | task_a v1.0.0 | claude-opus-5 | 0/1 | Pilot on an older version | `3a5af29e515a` |
| `archived_jobs/2026-12-23__14-41-42` | task_a v1.0.0 | oracle | 1/1 | Control on an older version | `49a1572215e0` |
| `archived_jobs/2026-12-23__14-43-15` | task_a v1.0.0 | nop | 0/1 | Control on an older version | `49a1572215e0` |
| `archived_jobs/2026-12-23__14-48-44` | task_a v1.0.0 | claude-opus-5 | 0/1 | Pilot on an older version | `49a1572215e0` |
| `archived_jobs/2026-12-23__15-32-08` | task_a v1.0.0 | oracle | 1/1 | Control on an older version | `633455b65c1e` |
| `archived_jobs/2026-12-23__15-39-31` | task_a v1.0.0 | oracle | 1/1, partial 1.00 | Control on an older version | `844642becc2b` |
| `archived_jobs/2026-12-23__15-40-25` | task_a v1.0.0 | nop | 0/1, partial 0.00 | Control on an older version | `844642becc2b` |
| `archived_jobs/2026-12-23__15-42-03` | task_a v1.0.0 | claude-opus-5 | 1/1, partial 1.00 | Pilot on an older version | `844642becc2b` |
| `archived_jobs/2026-12-23__15-54-21` | task_a v1.0.0 | claude-opus-5 | 4/10, partial 0.80 | Pilot on an older version | `844642becc2b` |
| `archived_jobs/2026-12-23__20-42-01` | task_b v2.0.0 | oracle | 1/1, partial 1.00 | Control on an older version | `19b359c99517` |
| `archived_jobs/2026-12-23__20-42-14` | task_b v2.0.0 | nop | 0/1, partial 0.00 | Control on an older version | `19b359c99517` |
| `archived_jobs/2026-12-23__20-45-08` | task_b v2.0.0 | claude-opus-5 | 2/2, partial 1.00 | Pilot on an older version | `19b359c99517` |
| `archived_jobs/2026-12-23__20-52-05` | task_c v3.0.0 | nop | 0/1, partial 0.00 | Control on an older version | `bc924b3d15c0` |
| `archived_jobs/2026-12-23__21-30-02` | task_b v3.0.0 | claude-opus-5 | 0/2, partial 0.67 | Task B pilot on the final version, not in the ten | `a1f7299009dd` |
| `archived_jobs/taskc-nop-v4-1` | task_c v4.1.0 | nop | 0/1, partial 0.00 | Control on an older version | `16966f70d802` |
| `archived_jobs/taskc-nop-v4-final` | task_c v4.0.0 | nop | 0/1, partial 0.00 | Control on an older version | `4380db5e801b` |
| `archived_jobs/taskc-oracle-manual` | task_c v4.1.0 | oracle | 1/1, partial 1.00 | Control on an older version | `16966f70d802` |
| `archived_jobs/taskc-oracle-v3` | task_c v3.0.0 | oracle | 1/1, partial 1.00 | Control on an older version | `bc924b3d15c0` |
| `archived_jobs/taskc-oracle-v4-1` | task_c v4.1.0 | oracle | 1/1, partial 1.00 | Control on an older version | `16966f70d802` |
| `archived_jobs/taskc-oracle-v4-final` | task_c v4.0.0 | oracle | 1/1, partial 1.00 | Control on an older version | `4380db5e801b` |
| `taskb-opus56` | task_b v3.0.0 | claude-opus-5-6 | 1/2, partial 0.83 | Exploratory second model | `a1f7299009dd` |
| `archived_jobs/taskc-opus-pilot` | task_c v3.0.0 | claude-opus-5 | 2/2, partial 1.00 | Earlier Task C pilot | `88ce8311b1ec` |
| `taskc-v4.0-no-rule` | task_c v4.0.0 | claude-opus-5 | 0/2, partial 0.25 | Earlier Task C pilot | `4380db5e801b` |
| `taskc-v4.1-explicit-rule` | task_c v4.1.0 | claude-opus-5 | 2/2, partial 1.00 | Previous Task C version, compared in the results | `16966f70d802` |

## Did not produce a result

| Folder in `jobs/` | Task | Model or control | Passed | Note | Task digest |
|---|---|---|---|---|---|
| `archived_jobs/2026-12-23__14-01-00` | task_a v1.0.0 | oracle | none | Interrupted | `720b73091b8c` |
| `archived_jobs/2026-12-23__14-03-34` | task_a v1.0.0 | oracle | none | Interrupted | `ca5af95eb5c9` |
| `archived_jobs/2026-12-23__14-11-31` | task_a v1.0.0 | claude-opus-5 | none | AgentAuthenticationError | `3a5af29e515a` |
| `archived_jobs/2026-12-23__14-38-41` | task_a v1.0.0 | oracle | none | RuntimeError | `2886e0c9e29a` |
| `archived_jobs/2026-12-23__23-16-20` | task_a2 v1.0.0 | nop | none | Interrupted | `390d7102ee71` |
| `archived_jobs/taskc-oracle-v4` | task_c v4.0.0 | oracle | none | CancelledError | `689c58932530` |

Runs that did not produce a result are not counted as model failures.

## Before publishing

- Each Claude Code trial has an `agent/sessions/` folder that holds a machine ID and a user ID.
  `.gitignore` now excludes these folders. `trajectory.json` has the full run.
- 79 session files from earlier runs were already pushed and remain in Git history.
- A pattern search on 2026-12-23 found no API keys, tokens or private keys. It cannot
  prove there are none.
- Logs contain local paths that include a username.
