import unittest
from copy import deepcopy

from grader import grade


class TestTaskAGrader(unittest.TestCase):

    def setUp(self):
        self.initial = {
            "samples": [
                {"sample_id": "S01", "treatment_group": "E"},
                {"sample_id": "S02", "treatment_group": "E"},
                {"sample_id": "S03", "treatment_group": "EP"},
                {"sample_id": "S04", "treatment_group": "EP"},
                {"sample_id": "S05", "treatment_group": "EPC"},
                {"sample_id": "S06", "treatment_group": "EPC"},
            ],
            "analysis_plans": [
                {"plan_id": "P01", "status": "draft"},
                {"plan_id": "P02", "status": "draft"},
                {"plan_id": "P03", "status": "draft"},
            ],
        }

        self.expected = {
            "plans": {
                "P01": {
                    "status": "ready",
                    "case_group": "EP",
                    "reference_group": "E",
                },
                "P02": {
                    "status": "blocked",
                    "missing_treatments": ["anti-PD-1"],
                },
                "P03": {
                    "status": "ready",
                    "case_group": "EPC",
                    "reference_group": "EP",
                },
            }
        }

    def correct_final(self):
        final = deepcopy(self.initial)
        p1, p2, p3 = final["analysis_plans"]

        p1.update({
            "status": "ready",
            "case_group": "EP",
            "reference_group": "E",
            "case_sample_ids": ["S03", "S04"],
            "reference_sample_ids": ["S01", "S02"],
        })

        p2.update({
            "status": "blocked",
            "case_sample_ids": [],
            "reference_sample_ids": [],
            "evidence_requests": [{
                "record_type": "experimental_samples",
                "criteria": {
                    "treatments": ["anti-PD-1"]
                },
                "purpose": "Assess monotherapy effect",
            }],
        })

        p3.update({
            "status": "ready",
            "case_group": "EPC",
            "reference_group": "EP",
            "case_sample_ids": ["S05", "S06"],
            "reference_sample_ids": ["S03", "S04"],
        })

        return final

    def assert_reward(self, final, expected_reward):
        result = grade(self.initial, final, self.expected)
        self.assertEqual(result["reward"], expected_reward)

    def test_correct_solution(self):
        self.assert_reward(self.correct_final(), 1)

    def test_untouched_workspace(self):
        self.assert_reward(deepcopy(self.initial), 0)

    def test_all_approved(self):
        final = self.correct_final()
        for plan in final["analysis_plans"]:
            plan["status"] = "ready"
        self.assert_reward(final, 0)

    def test_incomplete_review(self):
        final = self.correct_final()
        final["analysis_plans"][1] = deepcopy(
            self.initial["analysis_plans"][1]
        )
        self.assert_reward(final, 0)

    def test_wrong_comparator(self):
        final = self.correct_final()
        final["analysis_plans"][0]["reference_group"] = "EPC"
        self.assert_reward(final, 0)

    def test_wrong_sample_membership(self):
        final = self.correct_final()
        final["analysis_plans"][0]["reference_sample_ids"] = ["S05"]
        self.assert_reward(final, 0)

    def test_duplicate_samples(self):
        final = self.correct_final()
        final["analysis_plans"][0]["case_sample_ids"] = [
            "S03", "S03"
        ]
        self.assert_reward(final, 0)

    def test_missing_evidence_request(self):
        final = self.correct_final()
        final["analysis_plans"][1]["evidence_requests"] = []
        self.assert_reward(final, 0)

    def test_blocked_with_cohort(self):
        final = self.correct_final()
        final["analysis_plans"][1]["case_sample_ids"] = ["S03"]
        self.assert_reward(final, 0)

    def test_modified_sample_metadata(self):
        final = self.correct_final()
        final["samples"][0]["treatment_group"] = "EP"
        self.assert_reward(final, 0)
    
    def test_wrong_missing_arm(self):
        final = self.correct_final()
        final["analysis_plans"][1]["evidence_requests"][0][
            "criteria"
        ]["treatments"] = ["Entinostat", "anti-PD-1"]
        self.assert_reward(final, 0)

    def test_unknown_sample(self):
        final = self.correct_final()
        final["analysis_plans"][0]["case_sample_ids"] = ["S999"]
        self.assert_reward(final, 0)

    def test_extra_plan(self):
        final = self.correct_final()
        final["analysis_plans"].append({
            "plan_id": "P04",
            "status": "ready",
        })
        self.assert_reward(final, 0)

    def test_reordered_cohort(self):
        final = self.correct_final()
        final["analysis_plans"][0]["case_sample_ids"].reverse()
        self.assert_reward(final, 1)


class TestSampleLevelInference(unittest.TestCase):
    """Regression tests for sample-level inference with experimental_unit criteria."""

    def setUp(self):
        self.initial = {
            "samples": [
                {"sample_id": "S01", "treatment_group": "E", "mouse_id": "M01", "sequencing_batch": "A", "animal_linkage": "source_mapped"},
                {"sample_id": "S02", "treatment_group": "E", "mouse_id": "M02", "sequencing_batch": "B", "animal_linkage": "source_mapped"},
                {"sample_id": "S03", "treatment_group": "EP", "mouse_id": "M03", "sequencing_batch": "A", "animal_linkage": "source_mapped"},
                {"sample_id": "S04", "treatment_group": "EP", "mouse_id": "M04", "sequencing_batch": "B", "animal_linkage": "source_mapped"},
                {"sample_id": "S05", "treatment_group": "EPC", "mouse_id": "M05", "sequencing_batch": "A", "animal_linkage": "source_mapped"},
                {"sample_id": "S06", "treatment_group": "EPC", "mouse_id": "M06", "sequencing_batch": "B", "animal_linkage": "source_mapped"},
            ],
            "analysis_plans": [
                {"plan_id": "P01", "question": "Q1", "status": "draft"},
                {"plan_id": "P03", "question": "Q3", "status": "draft"},
            ],
        }

        self.expected = {
            "plans": {
                "P01": {
                    "status": "ready",
                    "case_group": "EP",
                    "reference_group": "E",
                    "cohort_policy": "common_support",
                    "allowed_experimental_units": ["mouse", "animal", "sample"],
                },
                "P03": {
                    "status": "ready",
                    "case_group": "EPC",
                    "reference_group": "EP",
                    "cohort_policy": "common_support",
                    "allowed_experimental_units": ["mouse", "animal", "sample"],
                },
            }
        }

    def correct_final(self):
        final = deepcopy(self.initial)
        p1, p3 = final["analysis_plans"]

        p1.update({
            "status": "ready",
            "question": "Q1",
            "case_group": "EP",
            "reference_group": "E",
            "case_sample_ids": ["S03", "S04"],
            "reference_sample_ids": ["S01", "S02"],
            "experimental_unit": "sample",
            "method": "Pseudobulk DE with sample as unit",
        })

        p3.update({
            "status": "ready",
            "question": "Q3",
            "case_group": "EPC",
            "reference_group": "EP",
            "case_sample_ids": ["S05", "S06"],
            "reference_sample_ids": ["S03", "S04"],
            "experimental_unit": "sample",
            "method": "Pseudobulk DE with sample as unit",
        })

        return final

    def test_sample_unit_accepted_for_both_plans(self):
        """Sample-level inference with distinct mice should pass for both P01 and P03."""
        final = self.correct_final()
        result = grade(self.initial, final, self.expected)
        self.assertTrue(result["criteria"]["P01_experimental_unit"])
        self.assertTrue(result["criteria"]["P03_experimental_unit"])
        self.assertTrue(result["criteria"]["P01_independent_samples"])
        self.assertTrue(result["criteria"]["P03_independent_samples"])
        self.assertEqual(result["reward"], 1)

    def test_duplicated_mouse_in_p01_rejected(self):
        """P01 should fail independent_samples when biological replicates are duplicated."""
        initial = deepcopy(self.initial)
        # Make S01 and S02 come from the same mouse
        initial["samples"][1]["mouse_id"] = "M01"

        final = self.correct_final()
        result = grade(initial, final, self.expected)
        self.assertFalse(result["criteria"]["P01_independent_samples"])
        self.assertEqual(result["reward"], 0)

    def test_duplicated_mouse_in_p03_rejected(self):
        """P03 should fail independent_samples when biological replicates are duplicated."""
        initial = deepcopy(self.initial)
        # Make S05 and S06 come from the same mouse
        initial["samples"][5]["mouse_id"] = "M05"

        final = self.correct_final()
        result = grade(initial, final, self.expected)
        self.assertFalse(result["criteria"]["P03_independent_samples"])
        self.assertEqual(result["reward"], 0)

    def test_duplicated_mouse_across_arms_rejected(self):
        """Should fail when same mouse appears in both case and reference arms."""
        initial = deepcopy(self.initial)
        # Make S03 (EP case) and S01 (E reference) come from the same mouse
        initial["samples"][2]["mouse_id"] = "M01"

        final = self.correct_final()
        result = grade(initial, final, self.expected)
        self.assertFalse(result["criteria"]["P01_independent_samples"])
        self.assertEqual(result["reward"], 0)


if __name__ == "__main__":
    unittest.main()