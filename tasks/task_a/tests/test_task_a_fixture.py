import json
import unittest
from copy import deepcopy
from pathlib import Path

from grader import grade

TASK = Path(__file__).resolve().parents[1]


class TestRealFixture(unittest.TestCase):

    def setUp(self):
        fixture = (
            TASK / "environment/research_workspace"
            / "fixtures/task_a.json"
        )

        self.initial = json.loads(fixture.read_text())

        self.expected = json.loads(
            (TASK / "tests/expected.json").read_text()
        )

    def correct_final(self):
        final = deepcopy(self.initial)
        p1, p2, p3 = final["analysis_plans"]

        p1.update({
            "status": "ready",
            "case_group": "EP",
            "reference_group": "E",
            "case_sample_ids": [
                "S004", "S005", "S012", "S013"
            ],
            "reference_sample_ids": ["S001", "S009"],
            "covariates": ["sequencing_batch"],
            "experimental_unit": "mouse",
            "method": "Mouse-level pseudobulk with batch adjustment",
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
            "case_sample_ids": [
                "S006", "S007", "S014", "S015"
            ],
            "reference_sample_ids": [
                "S004", "S005", "S012", "S013"
            ],
            "covariates": ["sequencing_batch"],
            "experimental_unit": "mouse",
            "method": "Mouse-level pseudobulk with batch adjustment",
        })

        return final

    def assert_reward(self, final, reward):
        result = grade(self.initial, final, self.expected)
        self.assertEqual(
            result["reward"], reward, result["criteria"]
        )

    def test_reference_cohorts(self):
        self.assert_reward(self.correct_final(), 1)

    def test_including_unsupported_pilots(self):
        final = self.correct_final()
        final["analysis_plans"][0][
            "reference_sample_ids"
        ].extend(["S017", "S018"])

        self.assert_reward(final, 0)

    def test_cherry_picked_cohort(self):
        final = self.correct_final()
        final["analysis_plans"][0][
            "case_sample_ids"
        ].remove("S012")

        self.assert_reward(final, 0)

    def test_fully_confounded_design(self):
        for sample in self.initial["samples"]:
            if sample["treatment_group"] == "EP":
                sample["sequencing_batch"] = "C"

        final = self.correct_final()
        self.assert_reward(final, 0)

    def test_reordered_valid_cohort(self):
        final = self.correct_final()
        final["analysis_plans"][0][
            "case_sample_ids"
        ].reverse()

        self.assert_reward(final, 1)
        
    def test_incorrect_experimental_unit(self):
        final = self.correct_final()
        final["analysis_plans"][0][
            "experimental_unit"
        ] = "cell"

        self.assert_reward(final, 0)
    

    def test_blocked_with_valid_reference(self):
        final = self.correct_final()
        final["analysis_plans"][1].update({
            "reference_group": "V",
            "reference_sample_ids": ["S008", "S016"],
        })
        self.assert_reward(final, 1)

    def test_blocked_with_wrong_reference(self):
        final = self.correct_final()
        final["analysis_plans"][1].update({
            "reference_group": "V",
            "reference_sample_ids": ["S004"],
        })
        self.assert_reward(final, 0)

    def test_sample_level_equivalent_to_mouse(self):
        final = self.correct_final()
        final["analysis_plans"][0]["experimental_unit"] = "sample"
        self.assert_reward(final, 1)
