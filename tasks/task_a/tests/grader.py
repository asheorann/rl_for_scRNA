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

def valid_supported_cohort(plan, target, samples):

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
            
            if target.get("cohort_policy") == "common_support":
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

            if "missing_treatments" in target:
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

    return {
        "reward": int(all(criteria.values())),
        "criteria": criteria,
    }