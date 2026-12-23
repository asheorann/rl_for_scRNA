# Task A — Experimental Design and Analysis Planning

## Objective
Evaluate whether an agent can turn experimental evidence
into scientifically defensible analysis plans.

## Reward
Binary reward:
- 1 if every required criterion passes.
- 0 otherwise.

Record individual criterion results as diagnostics.

## Required criteria
1. All requested investigations are finalized.
2. Each investigation has the correct disposition.
3. Registered comparisons match the scientific question.
4. Selected samples support the proposed comparison.
5. Missing experimental evidence is requested appropriately.
6. Evidence references are valid.
7. Unrelated records and immutable metadata remain unchanged.

## Grading principles
- Grade final state, not an exact trajectory.
- Allow scientifically defensible alternative solutions.
- Allow self-correction.
- Validate experimental design, not just covariate names.
- Separate statistical power from identifiability.
- Do not reward tool calls merely for occurring.

## Architecture
- One reusable grader across counterfactual worlds.
- World-specific expected outcomes remain verifier-only.
- Independently validate sample and comparison constraints.
- Test the grader locally before running Harbor.

## Adversarial tests

Expected reward 1:
- Correct reference solution.
- Scientifically valid alternative solution.
- Incorrect initial plan subsequently corrected.

Expected reward 0:
- Untouched workspace.
- Irrelevant edit.
- All plans approved.
- All plans blocked.
- One investigation left at draft.
- Correct disposition but wrong comparison.
- Correct comparison but invalid cohort.
- Duplicate or overlapping sample membership.
- Unsupported batch adjustment.
- Blocked missing-arm comparison with fabricated cohort.
- Missing or incorrect evidence request.
- Fabricated evidence references.
- Unrelated state modification.