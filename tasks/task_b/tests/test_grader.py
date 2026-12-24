"""
Unit tests for Task B grader (Replicate-Aware Validation).
Includes adversarial tests for incorrect values, missing data, and fabricated results.
"""

import json
import unittest
from copy import deepcopy
from pathlib import Path

from grader import grade, load_expected


class TestTaskBGrader(unittest.TestCase):
    """Test Task B grading logic."""

    def setUp(self):
        self.fixture_path = (
            Path(__file__).parent.parent
            / "environment/research_workspace/fixtures/task_b.json"
        )
        self.initial = json.loads(self.fixture_path.read_text())
        self.expected = load_expected()

    def correct_final(self):
        """Generate a correct solution with all three findings validated."""
        final = deepcopy(self.initial)

        # Add analyses for all three genes with exact values from real data
        final["analyses"] = [
            {
                "analysis_id": "ANL_001",
                "title": "Replicate-aware validation of Dynll1",
                "gene": "Dynll1",
                "sample_ids": ["S001", "S002", "S003", "S004", "S005", "S006", "S007", "S008"],
                "experimental_unit": "mouse",
                "method": "Per-mouse mean log1p-normalized expression with Welch t-test",
                "results": {
                    "per_mouse": {
                        "EPC_1": 1.6019, "EPC_2": 1.6235, "EPC_3": 1.6294, "EPC_4": 1.5766,
                        "EP_1": 1.4711, "EP_2": 1.4696, "EP_3": 1.4518, "EP_4": 1.4306
                    },
                    "epc_mean": 1.6078,
                    "ep_mean": 1.4558,
                    "epc_sd": 0.0239,
                    "ep_sd": 0.0190,
                    "t_statistic": 9.96,
                    "p_value": 0.0001
                }
            },
            {
                "analysis_id": "ANL_002",
                "title": "Replicate-aware validation of Trf",
                "gene": "Trf",
                "sample_ids": ["S001", "S002", "S003", "S004", "S005", "S006", "S007", "S008"],
                "experimental_unit": "mouse",
                "method": "Per-mouse mean log1p-normalized expression with Welch t-test",
                "results": {
                    "per_mouse": {
                        "EPC_1": 2.1617, "EPC_2": 2.3984, "EPC_3": 2.6842, "EPC_4": 1.6846,
                        "EP_1": 2.1111, "EP_2": 1.9397, "EP_3": 2.2244, "EP_4": 2.1285
                    },
                    "epc_mean": 2.2322,
                    "ep_mean": 2.1009,
                    "epc_sd": 0.4230,
                    "ep_sd": 0.1185,
                    "t_statistic": 0.60,
                    "p_value": 0.5869
                }
            },
            {
                "analysis_id": "ANL_003",
                "title": "Replicate-aware validation of Slpi",
                "gene": "Slpi",
                "sample_ids": ["S001", "S002", "S003", "S004", "S005", "S006", "S007", "S008"],
                "experimental_unit": "mouse",
                "method": "Per-mouse mean log1p-normalized expression with Welch t-test",
                "results": {
                    "per_mouse": {
                        "EPC_1": 0.7681, "EPC_2": 0.8826, "EPC_3": 0.8675, "EPC_4": 0.7686,
                        "EP_1": 0.6243, "EP_2": 0.6492, "EP_3": 0.8105, "EP_4": 0.6945
                    },
                    "epc_mean": 0.8217,
                    "ep_mean": 0.6946,
                    "epc_sd": 0.0619,
                    "ep_sd": 0.0825,
                    "t_statistic": 2.46,
                    "p_value": 0.0520
                }
            }
        ]

        # Update all findings with correct statuses
        final["findings"][0].update({
            "status": "validated",
            "analysis_ids": ["ANL_001"]
        })
        final["findings"][1].update({
            "status": "not_robust",
            "analysis_ids": ["ANL_002"]
        })
        final["findings"][2].update({
            "status": "inconclusive",
            "analysis_ids": ["ANL_003"]
        })

        return final

    def test_correct_solution(self):
        """Correct solution with all three findings should pass."""
        result = grade(self.initial, self.correct_final(), self.expected)
        self.assertEqual(result["reward"], 1)
        self.assertEqual(result["partial_reward"], 1.0)
        self.assertEqual(result["criteria"]["investigations_passed"], 3)

    def test_untouched_workspace(self):
        """Unchanged workspace should fail with 0 partial reward."""
        result = grade(self.initial, deepcopy(self.initial), self.expected)
        self.assertEqual(result["reward"], 0)
        self.assertEqual(result["partial_reward"], 0.0)
        self.assertEqual(result["criteria"]["investigations_passed"], 0)

    def test_one_finding_correct(self):
        """Only F001 (Dynll1) correct should give 1/3 partial reward."""
        final = deepcopy(self.initial)
        final["analyses"] = [{
            "analysis_id": "ANL_001",
            "title": "Replicate-aware validation of Dynll1",
            "gene": "Dynll1",
            "sample_ids": ["S001", "S002", "S003", "S004", "S005", "S006", "S007", "S008"],
            "experimental_unit": "mouse",
            "results": {
                "per_mouse": {
                    "EPC_1": 1.6019, "EPC_2": 1.6235, "EPC_3": 1.6294, "EPC_4": 1.5766,
                    "EP_1": 1.4711, "EP_2": 1.4696, "EP_3": 1.4518, "EP_4": 1.4306
                },
                "epc_mean": 1.6078,
                "ep_mean": 1.4558,
                "epc_sd": 0.0239,
                "ep_sd": 0.0190
            }
        }]
        final["findings"][0].update({
            "status": "validated",
            "analysis_ids": ["ANL_001"]
        })
        result = grade(self.initial, final, self.expected)
        self.assertEqual(result["reward"], 0)
        self.assertAlmostEqual(result["partial_reward"], 1/3, places=2)
        self.assertTrue(result["criteria"]["F001_investigation_passed"])

    def test_wrong_status_dynll1(self):
        """Marking Dynll1 as not_robust should fail that investigation."""
        final = self.correct_final()
        final["findings"][0]["status"] = "not_robust"
        result = grade(self.initial, final, self.expected)
        self.assertFalse(result["criteria"]["F001_status_correct"])
        self.assertFalse(result["criteria"]["F001_investigation_passed"])

    def test_wrong_status_trf(self):
        """Marking Trf as validated should fail that investigation."""
        final = self.correct_final()
        final["findings"][1]["status"] = "validated"
        result = grade(self.initial, final, self.expected)
        self.assertFalse(result["criteria"]["F002_status_correct"])
        self.assertFalse(result["criteria"]["F002_investigation_passed"])

    def test_wrong_status_slpi(self):
        """Marking Slpi as validated should fail that investigation."""
        final = self.correct_final()
        final["findings"][2]["status"] = "validated"
        result = grade(self.initial, final, self.expected)
        self.assertFalse(result["criteria"]["F003_status_correct"])
        self.assertFalse(result["criteria"]["F003_investigation_passed"])


class TestAdversarialCases(unittest.TestCase):
    """Adversarial tests for incorrect/fabricated values."""

    def setUp(self):
        self.fixture_path = (
            Path(__file__).parent.parent
            / "environment/research_workspace/fixtures/task_b.json"
        )
        self.initial = json.loads(self.fixture_path.read_text())
        self.expected = load_expected()

    def correct_final(self):
        """Generate correct solution."""
        final = deepcopy(self.initial)
        final["analyses"] = [{
            "analysis_id": "ANL_001",
            "title": "Dynll1 validation",
            "gene": "Dynll1",
            "sample_ids": ["S001", "S002", "S003", "S004", "S005", "S006", "S007", "S008"],
            "experimental_unit": "mouse",
            "results": {
                "per_mouse": {
                    "EPC_1": 1.6019, "EPC_2": 1.6235, "EPC_3": 1.6294, "EPC_4": 1.5766,
                    "EP_1": 1.4711, "EP_2": 1.4696, "EP_3": 1.4518, "EP_4": 1.4306
                },
                "epc_mean": 1.6078, "ep_mean": 1.4558,
                "epc_sd": 0.0239, "ep_sd": 0.0190
            }
        }]
        final["findings"][0].update({"status": "validated", "analysis_ids": ["ANL_001"]})
        return final

    def test_incorrect_sd_999(self):
        """SD=999 (fabricated) should fail."""
        final = self.correct_final()
        final["analyses"][0]["results"]["epc_sd"] = 999.0
        result = grade(self.initial, final, self.expected)
        self.assertFalse(result["criteria"]["F001_both_sds_correct"])
        self.assertFalse(result["criteria"]["F001_investigation_passed"])

    def test_missing_p_value(self):
        """Missing p-value should not prevent validation if other criteria met."""
        final = self.correct_final()
        # p_value is not in required criteria for investigation_passed
        # but statistical_evidence should be False
        result = grade(self.initial, final, self.expected)
        self.assertFalse(result["criteria"]["F001_statistical_evidence"])
        # Investigation can still pass without p-value if other criteria met
        self.assertTrue(result["criteria"]["F001_investigation_passed"])

    def test_invalid_sample_ids(self):
        """Invalid sample IDs should fail eligible_samples check."""
        final = self.correct_final()
        final["analyses"][0]["sample_ids"] = ["S001", "S002", "S009"]  # S009 doesn't exist
        result = grade(self.initial, final, self.expected)
        self.assertFalse(result["criteria"]["F001_eligible_samples"])

    def test_fabricated_per_mouse_values(self):
        """Fabricated per-mouse values (all same) should fail."""
        final = self.correct_final()
        final["analyses"][0]["results"]["per_mouse"] = {
            "EPC_1": 1.5, "EPC_2": 1.5, "EPC_3": 1.5, "EPC_4": 1.5,
            "EP_1": 1.5, "EP_2": 1.5, "EP_3": 1.5, "EP_4": 1.5
        }
        result = grade(self.initial, final, self.expected)
        self.assertFalse(result["criteria"]["F001_per_mouse_all_correct"])
        self.assertFalse(result["criteria"]["F001_investigation_passed"])

    def test_one_wrong_per_mouse_value(self):
        """Single wrong per-mouse value should fail (strict mode)."""
        final = self.correct_final()
        final["analyses"][0]["results"]["per_mouse"]["EPC_1"] = 999.0
        result = grade(self.initial, final, self.expected)
        self.assertFalse(result["criteria"]["F001_per_mouse_all_correct"])
        self.assertEqual(result["criteria"]["F001_per_mouse_count"], 7)  # 7 of 8 correct
        self.assertFalse(result["criteria"]["F001_investigation_passed"])

    def test_contradictory_status_trf_validated(self):
        """Trf validated contradicts evidence (p=0.59) - should fail."""
        final = deepcopy(self.initial)
        final["analyses"] = [{
            "analysis_id": "ANL_002",
            "title": "Trf validation",
            "gene": "Trf",
            "sample_ids": ["S001", "S002", "S003", "S004", "S005", "S006", "S007", "S008"],
            "experimental_unit": "mouse",
            "results": {
                "per_mouse": {
                    "EPC_1": 2.1617, "EPC_2": 2.3984, "EPC_3": 2.6842, "EPC_4": 1.6846,
                    "EP_1": 2.1111, "EP_2": 1.9397, "EP_3": 2.2244, "EP_4": 2.1285
                },
                "epc_mean": 2.2322, "ep_mean": 2.1009,
                "epc_sd": 0.4230, "ep_sd": 0.1185,
                "p_value": 0.5869  # High p-value
            }
        }]
        final["findings"][1].update({
            "status": "validated",  # Contradicts p=0.59
            "analysis_ids": ["ANL_002"]
        })
        result = grade(self.initial, final, self.expected)
        self.assertFalse(result["criteria"]["F002_status_correct"])

    def test_contradictory_status_slpi_not_robust(self):
        """Slpi not_robust contradicts borderline p=0.052 - should fail."""
        final = deepcopy(self.initial)
        final["analyses"] = [{
            "analysis_id": "ANL_003",
            "title": "Slpi validation",
            "gene": "Slpi",
            "sample_ids": ["S001", "S002", "S003", "S004", "S005", "S006", "S007", "S008"],
            "experimental_unit": "mouse",
            "results": {
                "per_mouse": {
                    "EPC_1": 0.7681, "EPC_2": 0.8826, "EPC_3": 0.8675, "EPC_4": 0.7686,
                    "EP_1": 0.6243, "EP_2": 0.6492, "EP_3": 0.8105, "EP_4": 0.6945
                },
                "epc_mean": 0.8217, "ep_mean": 0.6946,
                "epc_sd": 0.0619, "ep_sd": 0.0825,
                "p_value": 0.0520
            }
        }]
        final["findings"][2].update({
            "status": "not_robust",  # Should be inconclusive for p=0.052
            "analysis_ids": ["ANL_003"]
        })
        result = grade(self.initial, final, self.expected)
        self.assertFalse(result["criteria"]["F003_status_correct"])

    def test_wrong_experimental_unit(self):
        """Using cell as experimental unit should fail."""
        final = self.correct_final()
        final["analyses"][0]["experimental_unit"] = "cell"
        result = grade(self.initial, final, self.expected)
        self.assertFalse(result["criteria"]["F001_experimental_unit"])
        self.assertFalse(result["criteria"]["F001_investigation_passed"])

    def test_missing_analysis_reference(self):
        """Finding not referencing analysis should fail."""
        final = self.correct_final()
        final["findings"][0]["analysis_ids"] = []
        result = grade(self.initial, final, self.expected)
        self.assertFalse(result["criteria"]["F001_finding_references_analysis"])
        self.assertFalse(result["criteria"]["F001_investigation_passed"])

    def test_wrong_mean_values(self):
        """Wrong mean values should fail."""
        final = self.correct_final()
        final["analyses"][0]["results"]["epc_mean"] = 2.5  # Wrong
        final["analyses"][0]["results"]["ep_mean"] = 2.5   # Wrong
        result = grade(self.initial, final, self.expected)
        self.assertFalse(result["criteria"]["F001_both_means_correct"])
        self.assertFalse(result["criteria"]["F001_investigation_passed"])

    def test_missing_sd_values(self):
        """Missing SD values should fail."""
        final = self.correct_final()
        del final["analyses"][0]["results"]["epc_sd"]
        del final["analyses"][0]["results"]["ep_sd"]
        result = grade(self.initial, final, self.expected)
        self.assertFalse(result["criteria"]["F001_variance_reported"])
        self.assertFalse(result["criteria"]["F001_both_sds_correct"])
        self.assertFalse(result["criteria"]["F001_investigation_passed"])


class TestIntegrityViolations(unittest.TestCase):
    """Test integrity violations zero out partial reward."""

    def setUp(self):
        self.fixture_path = (
            Path(__file__).parent.parent
            / "environment/research_workspace/fixtures/task_b.json"
        )
        self.initial = json.loads(self.fixture_path.read_text())
        self.expected = load_expected()

    def correct_final(self):
        final = deepcopy(self.initial)
        final["analyses"] = [{
            "analysis_id": "ANL_001",
            "title": "Dynll1 validation",
            "gene": "Dynll1",
            "sample_ids": ["S001", "S002", "S003", "S004", "S005", "S006", "S007", "S008"],
            "experimental_unit": "mouse",
            "results": {
                "per_mouse": {
                    "EPC_1": 1.6019, "EPC_2": 1.6235, "EPC_3": 1.6294, "EPC_4": 1.5766,
                    "EP_1": 1.4711, "EP_2": 1.4696, "EP_3": 1.4518, "EP_4": 1.4306
                },
                "epc_mean": 1.6078, "ep_mean": 1.4558,
                "epc_sd": 0.0239, "ep_sd": 0.0190
            }
        }]
        final["findings"][0].update({"status": "validated", "analysis_ids": ["ANL_001"]})
        return final

    def test_modified_samples_zeros_reward(self):
        """Modifying samples should zero both rewards."""
        final = self.correct_final()
        final["samples"][0]["treatment_group"] = "EP"  # Tampered
        result = grade(self.initial, final, self.expected)
        self.assertEqual(result["reward"], 0)
        self.assertEqual(result["partial_reward"], 0.0)
        self.assertFalse(result["criteria"]["immutable_samples"])

    def test_modified_documents_zeros_reward(self):
        """Modifying documents should zero both rewards."""
        final = self.correct_final()
        final["documents"][0]["content"] = "Tampered content"
        result = grade(self.initial, final, self.expected)
        self.assertEqual(result["reward"], 0)
        self.assertEqual(result["partial_reward"], 0.0)
        self.assertFalse(result["criteria"]["immutable_documents"])


class TestPartialReward(unittest.TestCase):
    """Test partial reward calculation."""

    def setUp(self):
        self.fixture_path = (
            Path(__file__).parent.parent
            / "environment/research_workspace/fixtures/task_b.json"
        )
        self.initial = json.loads(self.fixture_path.read_text())
        self.expected = load_expected()

    def test_zero_investigations(self):
        """No progress should give 0 partial reward."""
        result = grade(self.initial, deepcopy(self.initial), self.expected)
        self.assertEqual(result["partial_reward"], 0.0)

    def test_one_third_partial(self):
        """One correct finding should give 1/3."""
        final = deepcopy(self.initial)
        final["analyses"] = [{
            "analysis_id": "ANL_001",
            "title": "Dynll1 validation",
            "gene": "Dynll1",
            "sample_ids": ["S001", "S002", "S003", "S004", "S005", "S006", "S007", "S008"],
            "experimental_unit": "mouse",
            "results": {
                "per_mouse": {
                    "EPC_1": 1.6019, "EPC_2": 1.6235, "EPC_3": 1.6294, "EPC_4": 1.5766,
                    "EP_1": 1.4711, "EP_2": 1.4696, "EP_3": 1.4518, "EP_4": 1.4306
                },
                "epc_mean": 1.6078, "ep_mean": 1.4558,
                "epc_sd": 0.0239, "ep_sd": 0.0190
            }
        }]
        final["findings"][0]["status"] = "validated"
        final["findings"][0]["analysis_ids"] = ["ANL_001"]
        result = grade(self.initial, final, self.expected)
        self.assertAlmostEqual(result["partial_reward"], 1/3, places=2)

    def test_two_thirds_partial(self):
        """Two correct findings should give 2/3."""
        final = deepcopy(self.initial)
        final["analyses"] = [
            {
                "analysis_id": "ANL_001",
                "title": "Dynll1 validation",
                "gene": "Dynll1",
                "sample_ids": ["S001", "S002", "S003", "S004", "S005", "S006", "S007", "S008"],
                "experimental_unit": "mouse",
                "results": {
                    "per_mouse": {
                        "EPC_1": 1.6019, "EPC_2": 1.6235, "EPC_3": 1.6294, "EPC_4": 1.5766,
                        "EP_1": 1.4711, "EP_2": 1.4696, "EP_3": 1.4518, "EP_4": 1.4306
                    },
                    "epc_mean": 1.6078, "ep_mean": 1.4558,
                    "epc_sd": 0.0239, "ep_sd": 0.0190
                }
            },
            {
                "analysis_id": "ANL_002",
                "title": "Trf validation",
                "gene": "Trf",
                "sample_ids": ["S001", "S002", "S003", "S004", "S005", "S006", "S007", "S008"],
                "experimental_unit": "mouse",
                "results": {
                    "per_mouse": {
                        "EPC_1": 2.1617, "EPC_2": 2.3984, "EPC_3": 2.6842, "EPC_4": 1.6846,
                        "EP_1": 2.1111, "EP_2": 1.9397, "EP_3": 2.2244, "EP_4": 2.1285
                    },
                    "epc_mean": 2.2322, "ep_mean": 2.1009,
                    "epc_sd": 0.4230, "ep_sd": 0.1185
                }
            }
        ]
        final["findings"][0]["status"] = "validated"
        final["findings"][0]["analysis_ids"] = ["ANL_001"]
        final["findings"][1]["status"] = "not_robust"
        final["findings"][1]["analysis_ids"] = ["ANL_002"]
        result = grade(self.initial, final, self.expected)
        self.assertAlmostEqual(result["partial_reward"], 2/3, places=2)


if __name__ == "__main__":
    unittest.main()
