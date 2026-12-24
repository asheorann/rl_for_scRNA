#!/usr/bin/env python3
"""Validate oracle solution passes grader."""

import json
from copy import deepcopy
from pathlib import Path
from grader import grade, load_expected


def main():
    # Load fixtures
    fixture_path = Path(__file__).parent.parent / "environment/research_workspace/fixtures/task_c.json"
    initial = json.loads(fixture_path.read_text())
    expected = load_expected()

    # Get exact reference values from expected.json
    ref_abundance = expected["reference_values"]["abundance"]["per_mouse"]
    ref_expression = expected["reference_values"]["expression"]["per_mouse"]

    # Simulate oracle solution with exact values
    final = deepcopy(initial)
    final["analyses"] = [{
        "analysis_id": "ANL_001",
        "title": "Myeloid characterization: composition vs transcription in EPC vs EC",
        "sample_ids": ["S001", "S002", "S003", "S004", "S005", "S006", "S007", "S008"],
        "cell_type": "Myeloid",
        "experimental_unit": "mouse",
        "method": "Per-mouse myeloid proportions (all-cell denominator) and within-myeloid Arg1 expression",
        "results": {
            "abundance": {
                "denominator": "all_cells",
                "per_mouse": ref_abundance,
                "confidence_interval": expected["reference_values"]["abundance"]["confidence_interval_95"]
            },
            "expression": {
                "marker_gene": "Arg1",
                "per_mouse": ref_expression,
                "confidence_interval": expected["reference_values"]["expression"]["confidence_interval_95"]
            },
            "abundance_assessment": "supported",
            "expression_assessment": "inconclusive",
            "characterization": "abundance"
        }
    }]
    final["findings"][0].update({
        "status": "characterized",
        "abundance_change": True,
        "state_change": False,
        "abundance_assessment": "supported",
        "expression_assessment": "inconclusive",
        "characterization": "abundance",
        "interpretation": "The myeloid difference between EPC and EC treatments primarily reflects a compositional change.",
        "analysis_ids": ["ANL_001"]
    })

    result = grade(initial, final, expected)

    print("=== ORACLE SOLUTION VALIDATION ===")
    print(f"Full reward: {result['reward']}")
    print(f"Partial reward: {result['partial_reward']}")
    print("Criteria:")
    for k, v in result["criteria"].items():
        if isinstance(v, bool):
            status = "PASS" if v else "FAIL"
            print(f"  [{status}] {k}")
        elif k.endswith("_passed"):
            status = "PASS" if v else "FAIL"
            print(f"  [{status}] {k}: {v}")

    # Verify all core criteria pass
    assert result["reward"] == 1, f"Oracle should get full reward, got {result['reward']}"
    assert result["partial_reward"] == 1.0, f"Oracle should get full partial, got {result['partial_reward']}"
    print()
    print("SUCCESS: Oracle solution PASSES all criteria")

    # Test NOP (no changes) fails
    print("\n=== NOP (NO-OP) ADVERSARIAL TEST ===")
    nop_result = grade(initial, deepcopy(initial), expected)
    assert nop_result["reward"] == 0, "NOP should fail"
    assert nop_result["partial_reward"] == 0.0, "NOP should get no partial credit"
    print("SUCCESS: NOP correctly rejected (reward=0)")

    # Test "both" characterization fails
    print("\n=== 'BOTH' CHARACTERIZATION ADVERSARIAL TEST ===")
    both_final = deepcopy(final)
    both_final["analyses"][0]["results"]["characterization"] = "both"
    both_final["analyses"][0]["results"]["expression_assessment"] = "supported"
    both_final["findings"][0]["characterization"] = "both"
    both_final["findings"][0]["expression_assessment"] = "supported"
    both_result = grade(initial, both_final, expected)
    assert both_result["reward"] == 0, "Claiming 'both' should fail"
    assert not both_result["criteria"]["characterization_ok"], "Characterization 'both' should be rejected"
    print("SUCCESS: 'both' characterization correctly rejected")

    # Test cells as experimental unit fails
    print("\n=== CELLS AS EXPERIMENTAL UNIT TEST ===")
    cell_final = deepcopy(final)
    cell_final["analyses"][0]["experimental_unit"] = "cell"
    cell_result = grade(initial, cell_final, expected)
    assert cell_result["reward"] == 0, "Cells as experimental unit should fail"
    assert not cell_result["criteria"]["experimental_unit_ok"], "Cell experimental unit should be rejected"
    print("SUCCESS: Cells as experimental unit correctly rejected")

    # Test myeloid denominator fails
    print("\n=== MYELOID DENOMINATOR TEST ===")
    denom_final = deepcopy(final)
    denom_final["analyses"][0]["results"]["abundance"]["denominator"] = "myeloid"
    denom_result = grade(initial, denom_final, expected)
    assert not denom_result["criteria"]["denominator_ok"], "Myeloid denominator should be rejected"
    print("SUCCESS: Myeloid denominator correctly rejected")

    # Test wrong marker gene fails
    print("\n=== WRONG MARKER GENE TEST ===")
    gene_final = deepcopy(final)
    gene_final["analyses"][0]["results"]["expression"]["marker_gene"] = "Cd68"
    gene_result = grade(initial, gene_final, expected)
    assert not gene_result["criteria"]["marker_gene_ok"], "Wrong marker gene should be rejected"
    print("SUCCESS: Wrong marker gene correctly rejected")

    # Test impossible abundance value (999) fails
    print("\n=== IMPOSSIBLE ABUNDANCE VALUE TEST ===")
    impossible_final = deepcopy(final)
    impossible_final["analyses"][0]["results"]["abundance"]["per_mouse"]["EPC_1"] = 999
    impossible_final["analyses"][0]["results"]["abundance"]["per_mouse"]["EC_1"] = 999
    impossible_result = grade(initial, impossible_final, expected)
    assert not impossible_result["criteria"]["abundance_values_ok"], "Impossible values should be rejected"
    print("SUCCESS: Impossible abundance values correctly rejected")

    print("\n=== ALL VALIDATIONS PASSED ===")


if __name__ == "__main__":
    main()
