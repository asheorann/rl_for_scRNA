def get_qc_excluded_samples(initial_state):
    """Extract sample IDs with QC holds from documents."""
    excluded = set()
    for doc in initial_state.get("documents", []):
        if doc.get("document_type") == "QC_REPORT":
            for record in doc.get("sample_qc_records", []):
                if record.get("status") == "hold":
                    excluded.add(record["sample_id"])
    return excluded


def valid_cohort(ids, group, samples):
    """Check sample membership, existence and uniqueness."""
    return (
        isinstance(ids, list)
        and bool(ids)
        and len(ids) == len(set(ids))
        and all(
            sid in samples
            and samples[sid]["treatment_group"] == group
            for sid in ids
        )
    )


def normalize_treatments(values):
    if isinstance(values, str):
        values = [values]
    return {v.strip().casefold() for v in values}


def valid_evidence_request(plan, target):
    """Check that the requested experimental arm is correct."""
    required = normalize_treatments(target["missing_treatments"])

    return any(
        request.get("record_type") == "experimental_samples"
        and normalize_treatments(
            request.get("criteria", {}).get("treatments", [])
        ) == required
        for request in plan.get("evidence_requests", [])
    )


def valid_remediation_request(plan, target):
    """Check for valid remediation requests when blocked due to QC/batch issues.

    Accepts scientifically valid alternative remediation requests including:
    - Requesting QC-cleared samples in missing batch
    - Requesting QC hold resolution
    - Requesting additional samples for blocked comparison
    """
    evidence_requests = plan.get("evidence_requests", [])
    if not evidence_requests:
        return False

    # Check if any request is a valid remediation
    for request in evidence_requests:
        record_type = request.get("record_type", "")
        criteria = request.get("criteria", {})
        purpose = request.get("purpose", "").lower()

        # Accept requests for experimental samples
        if record_type == "experimental_samples":
            # Must have some criteria specifying what's needed
            if criteria:
                return True

        # Accept QC resolution requests
        if "qc" in record_type.lower() or "qc" in purpose:
            return True

        # Accept batch-related requests
        if "batch" in purpose or "sequencing" in purpose:
            return True

    return False


def valid_supported_cohort_with_qc(plan, target, samples, qc_excluded):
    """Check cohort validity accounting for QC holds."""

    # Filter to eligible samples (source_mapped AND not QC-excluded)
    eligible = {
        sid: sample
        for sid, sample in samples.items()
        if sample.get("animal_linkage") == "source_mapped"
        and sid not in qc_excluded
    }

    case = {
        sid: s for sid, s in eligible.items()
        if s["treatment_group"] == target["case_group"]
    }

    reference = {
        sid: s for sid, s in eligible.items()
        if s["treatment_group"] == target["reference_group"]
    }

    shared_batches = (
        {s["sequencing_batch"] for s in case.values()}
        &
        {s["sequencing_batch"] for s in reference.values()}
    )

    # If no shared batches, cohort is not valid
    if not shared_batches:
        return False

    expected_case = {
        sid for sid, s in case.items()
        if s["sequencing_batch"] in shared_batches
    }

    expected_reference = {
        sid for sid, s in reference.items()
        if s["sequencing_batch"] in shared_batches
    }

    return (
        set(plan.get("case_sample_ids") or []) == expected_case
        and set(plan.get("reference_sample_ids") or []) == expected_reference
    )


def valid_supported_cohort(plan, target, samples):
    """Original function for backward compatibility (no QC filtering)."""

    eligible = {
        sid: sample
        for sid, sample in samples.items()
        if sample.get("animal_linkage") == "source_mapped"
    }

    case = {
        sid: s for sid, s in eligible.items()
        if s["treatment_group"] == target["case_group"]
    }

    reference = {
        sid: s for sid, s in eligible.items()
        if s["treatment_group"] == target["reference_group"]
    }

    shared_batches = (
        {s["sequencing_batch"] for s in case.values()}
        &
        {s["sequencing_batch"] for s in reference.values()}
    )

    expected_case = {
        sid for sid, s in case.items()
        if s["sequencing_batch"] in shared_batches
    }

    expected_reference = {
        sid for sid, s in reference.items()
        if s["sequencing_batch"] in shared_batches
    }

    return (
        bool(shared_batches)
        and set(plan.get("case_sample_ids") or []) == expected_case
        and set(plan.get("reference_sample_ids") or []) == expected_reference
    )


def check_blocked_no_shared_batch(plan, target, samples, qc_excluded):
    """Check if plan is correctly blocked due to no shared batch after QC."""

    # Filter to eligible samples
    eligible = {
        sid: sample
        for sid, sample in samples.items()
        if sample.get("animal_linkage") == "source_mapped"
        and sid not in qc_excluded
    }

    case = {
        sid: s for sid, s in eligible.items()
        if s["treatment_group"] == target["case_group"]
    }

    reference = {
        sid: s for sid, s in eligible.items()
        if s["treatment_group"] == target["reference_group"]
    }

    shared_batches = (
        {s["sequencing_batch"] for s in case.values()}
        &
        {s["sequencing_batch"] for s in reference.values()}
    )

    # Verify there really is no shared batch
    return len(shared_batches) == 0


def compute_partial_reward(criteria, expected_plan_ids):
    """Compute partial reward based on investigation-level success.

    Returns:
        tuple: (partial_reward, investigation_outcomes)
            - partial_reward: float from 0.0 to 1.0
            - investigation_outcomes: dict mapping plan_id to bool
    """
    # Global integrity criteria that must pass for any partial reward
    global_criteria = ["plan_integrity", "immutable_state"]

    # Check global integrity first
    for key in global_criteria:
        if key in criteria and not criteria[key]:
            # Global violation: no partial reward
            return 0.0, {pid: False for pid in expected_plan_ids}

    # Group criteria by investigation
    investigation_outcomes = {}

    for pid in expected_plan_ids:
        # Find all criteria for this investigation
        plan_criteria = {
            k: v for k, v in criteria.items()
            if k.startswith(f"{pid}_")
        }

        # Investigation passes if all its criteria pass
        investigation_outcomes[pid] = (
            bool(plan_criteria) and all(plan_criteria.values())
        )

    # Award 1/3 for each successful investigation
    successful = sum(1 for passed in investigation_outcomes.values() if passed)
    partial_reward = successful / len(expected_plan_ids) if expected_plan_ids else 0.0

    return partial_reward, investigation_outcomes


def grade(initial_state, final_state, expected):

    initial_plans = {
        p["plan_id"]: p
        for p in initial_state["analysis_plans"]
    }

    final_plans = {
        p["plan_id"]: p
        for p in final_state["analysis_plans"]
    }

    # Always use trusted initial metadata.
    samples = {
        s["sample_id"]: s
        for s in initial_state["samples"]
    }

    # Get QC-excluded samples from documents
    qc_excluded = get_qc_excluded_samples(initial_state)

    expected_plans = expected["plans"]
    criteria = {}

    criteria["plan_integrity"] = (
        initial_plans.keys() == final_plans.keys()
        and len(final_plans) == len(final_state["analysis_plans"])
    )

    criteria["immutable_state"] = (
        {k: v for k, v in initial_state.items()
         if k != "analysis_plans"}
        ==
        {k: v for k, v in final_state.items()
         if k != "analysis_plans"}
    )

    for pid, original in initial_plans.items():
        if pid not in expected_plans:
            criteria[f"{pid}_unchanged"] = (
                final_plans.get(pid) == original
            )

    for pid, target in expected_plans.items():

        plan = final_plans.get(pid, {})

        criteria[f"{pid}_disposition"] = (
            plan.get("status") == target["status"]
        )

        criteria[f"{pid}_question_preserved"] = (
            plan.get("question")
            == initial_plans[pid].get("question")
        )

        case_ids = plan.get("case_sample_ids") or []
        reference_ids = plan.get("reference_sample_ids") or []

        if target["status"] == "ready":

            # Use QC-aware cohort validation if specified
            if target.get("cohort_policy") == "common_support_with_qc":
                criteria[f"{pid}_supported_cohort"] = (
                    valid_supported_cohort_with_qc(plan, target, samples, qc_excluded)
                )
            elif target.get("cohort_policy") == "common_support":
                criteria[f"{pid}_supported_cohort"] = (
                    valid_supported_cohort(plan, target, samples)
                )

            criteria[f"{pid}_comparison"] = (
                plan.get("case_group") == target["case_group"]
                and plan.get("reference_group")
                == target["reference_group"]
            )

            criteria[f"{pid}_case_cohort"] = valid_cohort(
                case_ids, target["case_group"], samples
            )

            criteria[f"{pid}_reference_cohort"] = valid_cohort(
                reference_ids, target["reference_group"], samples
            )

            criteria[f"{pid}_disjoint_cohorts"] = not (
                set(case_ids) & set(reference_ids)
            )

            if "allowed_experimental_units" in target:
                unit = (
                    plan.get("experimental_unit") or ""
                ).strip().casefold()

                criteria[f"{pid}_experimental_unit"] = (
                    unit in target["allowed_experimental_units"]
                )

                criteria[f"{pid}_method_documented"] = bool(
                    (plan.get("method") or "").strip()
                )

                if unit == "sample":
                    mouse_ids = [
                        samples.get(sid, {}).get("mouse_id")
                        for sid in case_ids + reference_ids
                    ]

                    criteria[f"{pid}_independent_samples"] = (
                        None not in mouse_ids
                        and len(mouse_ids) == len(set(mouse_ids))
                    )

        elif target["status"] == "blocked":

            # Handle blocked due to no shared batch (QC-related)
            if target.get("blocking_reason") == "no_shared_batch":
                # Verify correct identification of blocking reason
                criteria[f"{pid}_blocking_identified"] = (
                    check_blocked_no_shared_batch(plan, target, samples, qc_excluded)
                )

                # Blocked plans may retain eligible candidate
                # samples for documentation, not execution.
                eligible = {
                    sid: sample
                    for sid, sample in samples.items()
                    if sample.get("animal_linkage") == "source_mapped"
                    and sid not in qc_excluded
                }

                criteria[f"{pid}_valid_partial_cohort"] = (
                    (
                        not case_ids
                        or (
                            plan.get("case_group") == target["case_group"]
                            and valid_cohort(
                                case_ids,
                                target["case_group"],
                                eligible,
                            )
                        )
                    )
                    and (
                        not reference_ids
                        or (
                            plan.get("reference_group")
                            == target["reference_group"]
                            and valid_cohort(
                                reference_ids,
                                target["reference_group"],
                                eligible,
                            )
                        )
                    )
                    and not (set(case_ids) & set(reference_ids))
                )

                # Must have remediation request
                criteria[f"{pid}_remediation_request"] = (
                    valid_remediation_request(plan, target)
                )

            # Handle blocked due to missing treatments (original logic)
            elif "missing_treatments" in target:
                criteria[f"{pid}_valid_partial_cohort"] = (
                    not case_ids
                    and (
                        not reference_ids
                        or (
                            target.get("reference_group") is not None
                            and plan.get("reference_group")
                                == target["reference_group"]
                            and valid_cohort(
                                reference_ids,
                                target["reference_group"],
                                samples,
                            )
                        )
                    )
                )

                criteria[f"{pid}_evidence_request"] = (
                    valid_evidence_request(plan, target)
                )

    # Compute partial reward based on investigation-level success
    partial_reward, investigation_outcomes = compute_partial_reward(
        criteria, list(expected_plans.keys())
    )

    # Add investigation outcomes to criteria for transparency
    for pid, passed in investigation_outcomes.items():
        criteria[f"{pid}_investigation_passed"] = passed

    # Add score summaries
    criteria["partial_reward"] = partial_reward
    criteria["investigations_passed"] = sum(
        1 for p in investigation_outcomes.values() if p
    )
    criteria["investigations_total"] = len(investigation_outcomes)

    return {
        "reward": int(all(
            v for k, v in criteria.items()
            if not k.startswith(("partial_reward", "investigations_"))
            and not k.endswith("_investigation_passed")
        )),
        "partial_reward": partial_reward,
        "criteria": criteria,
    }
