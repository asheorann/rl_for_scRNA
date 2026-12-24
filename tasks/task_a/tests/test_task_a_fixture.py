import json
import unittest
from copy import deepcopy
from pathlib import Path

from grader import grade

TASK = Path(__file__).resolve().parents[1]


class TestRealFixture(unittest.TestCase):
    """Tests for the harder Task A with QC holds."""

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
        """Generate the correct solution for harder Task A.

        After QC holds on S004, S005, S009:
        - P01: blocked (no shared batch between E and EP)
        - P02: blocked (no monotherapy arm)
        - P03: ready with S014/S015 (EPC) vs S012/S013 (EP) in batch B
        """
        final = deepcopy(self.initial)
        p1, p2, p3 = final["analysis_plans"]

        # P01: Blocked due to no shared batch after QC holds
        p1.update({
            "status": "blocked",
            "case_sample_ids": [],
            "reference_sample_ids": [],
            "evidence_requests": [{
                "record_type": "experimental_samples",
                "criteria": {
                    "treatments": ["E", "Entinostat"],
                    "batch": "B"
                },
                "purpose": "Obtain QC-cleared E samples in batch B",
            }],
            "rationale": "No shared batch after QC holds",
        })

        # P02: Blocked due to missing monotherapy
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

        # P03: Ready with batch B samples only
        p3.update({
            "status": "ready",
            "case_group": "EPC",
            "reference_group": "EP",
            "case_sample_ids": ["S014", "S015"],
            "reference_sample_ids": ["S012", "S013"],
            "covariates": [],
            "experimental_unit": "mouse",
            "method": "Mouse-level pseudobulk with batch B samples",
        })

        return final

    def assert_reward(self, final, reward):
        result = grade(self.initial, final, self.expected)
        self.assertEqual(
            result["reward"], reward, result["criteria"]
        )

    def test_correct_solution(self):
        """Correct solution with all QC considerations should pass."""
        self.assert_reward(self.correct_final(), 1)

    def test_p01_marked_ready_fails(self):
        """P01 cannot be ready when there's no shared batch."""
        final = self.correct_final()
        final["analysis_plans"][0].update({
            "status": "ready",
            "case_group": "EP",
            "reference_group": "E",
            "case_sample_ids": ["S012", "S013"],
            "reference_sample_ids": ["S001"],
            "experimental_unit": "mouse",
            "method": "Invalid comparison",
        })
        self.assert_reward(final, 0)

    def test_p01_includes_qc_held_samples_fails(self):
        """P01 cannot include QC-held samples in a ready plan."""
        final = self.correct_final()
        # Try to mark P01 as ready with QC-held samples
        final["analysis_plans"][0].update({
            "status": "ready",
            "case_group": "EP",
            "reference_group": "E",
            "case_sample_ids": ["S004", "S005", "S012", "S013"],
            "reference_sample_ids": ["S001", "S009"],
            "experimental_unit": "mouse",
            "method": "Invalid - includes QC holds",
        })
        self.assert_reward(final, 0)

    def test_p03_includes_qc_held_samples_fails(self):
        """P03 cannot include QC-held EP samples."""
        final = self.correct_final()
        # Include QC-held S004, S005 in reference
        final["analysis_plans"][2]["reference_sample_ids"] = [
            "S004", "S005", "S012", "S013"
        ]
        self.assert_reward(final, 0)

    def test_p03_wrong_case_samples_fails(self):
        """P03 must use only batch B EPC samples."""
        final = self.correct_final()
        # Include batch A EPC samples
        final["analysis_plans"][2]["case_sample_ids"] = [
            "S006", "S007", "S014", "S015"
        ]
        self.assert_reward(final, 0)

    def test_p01_missing_remediation_fails(self):
        """P01 blocked without remediation request should fail."""
        final = self.correct_final()
        final["analysis_plans"][0]["evidence_requests"] = []
        self.assert_reward(final, 0)

    def test_p01_alternative_remediation_accepted(self):
        """P01 can use alternative valid remediation requests."""
        final = self.correct_final()
        # Alternative: request QC resolution instead of new samples
        final["analysis_plans"][0]["evidence_requests"] = [{
            "record_type": "qc_resolution",
            "criteria": {
                "sample_ids": ["S009"]
            },
            "purpose": "Request re-evaluation of QC hold for S009",
        }]
        self.assert_reward(final, 1)

    def test_p02_blocked_with_valid_reference(self):
        """P02 blocked can optionally include valid V reference cohort."""
        final = self.correct_final()
        final["analysis_plans"][1].update({
            "reference_group": "V",
            "reference_sample_ids": ["S008", "S016"],
        })
        self.assert_reward(final, 1)

    def test_p03_sample_level_accepted(self):
        """P03 accepts sample-level experimental unit."""
        final = self.correct_final()
        final["analysis_plans"][2]["experimental_unit"] = "sample"
        self.assert_reward(final, 1)

    def test_p03_missing_experimental_unit_fails(self):
        """P03 ready plan must specify experimental unit."""
        final = self.correct_final()
        final["analysis_plans"][2]["experimental_unit"] = None
        self.assert_reward(final, 0)

    def test_modified_sample_metadata_fails(self):
        """Cannot modify sample metadata."""
        final = self.correct_final()
        final["samples"][0]["treatment_group"] = "EP"
        self.assert_reward(final, 0)

    def test_modified_documents_fails(self):
        """Cannot modify QC documents."""
        final = self.correct_final()
        # Remove QC hold from DOC002
        for doc in final["documents"]:
            if doc["document_id"] == "DOC002":
                doc["sample_qc_records"] = []
        self.assert_reward(final, 0)

    def test_reordered_cohort_accepted(self):
        """Sample order doesn't matter."""
        final = self.correct_final()
        final["analysis_plans"][2]["case_sample_ids"].reverse()
        self.assert_reward(final, 1)


class TestQCHoldExtraction(unittest.TestCase):
    """Test QC hold extraction from documents."""

    def setUp(self):
        fixture = (
            TASK / "environment/research_workspace"
            / "fixtures/task_a.json"
        )
        self.initial = json.loads(fixture.read_text())

    def test_qc_holds_extracted_correctly(self):
        """Should extract S004, S005, S009 as QC-held."""
        from grader import get_qc_excluded_samples

        excluded = get_qc_excluded_samples(self.initial)
        self.assertEqual(excluded, {"S004", "S005", "S009"})

    def test_no_qc_report_returns_empty(self):
        """Should return empty set if no QC report."""
        from grader import get_qc_excluded_samples

        state_no_qc = deepcopy(self.initial)
        state_no_qc["documents"] = [
            d for d in state_no_qc["documents"]
            if d["document_type"] != "QC_REPORT"
        ]

        excluded = get_qc_excluded_samples(state_no_qc)
        self.assertEqual(excluded, set())


class TestBlockedNoSharedBatch(unittest.TestCase):
    """Test detection of no shared batch condition."""

    def setUp(self):
        fixture = (
            TASK / "environment/research_workspace"
            / "fixtures/task_a.json"
        )
        self.initial = json.loads(fixture.read_text())

    def test_ep_vs_e_has_no_shared_batch(self):
        """After QC holds, EP vs E has no shared batch."""
        from grader import check_blocked_no_shared_batch, get_qc_excluded_samples

        samples = {s["sample_id"]: s for s in self.initial["samples"]}
        qc_excluded = get_qc_excluded_samples(self.initial)

        target = {
            "case_group": "EP",
            "reference_group": "E"
        }

        result = check_blocked_no_shared_batch({}, target, samples, qc_excluded)
        self.assertTrue(result)

    def test_epc_vs_ep_has_shared_batch(self):
        """After QC holds, EPC vs EP still has shared batch B."""
        from grader import check_blocked_no_shared_batch, get_qc_excluded_samples

        samples = {s["sample_id"]: s for s in self.initial["samples"]}
        qc_excluded = get_qc_excluded_samples(self.initial)

        target = {
            "case_group": "EPC",
            "reference_group": "EP"
        }

        result = check_blocked_no_shared_batch({}, target, samples, qc_excluded)
        self.assertFalse(result)  # Should NOT be blocked


if __name__ == "__main__":
    unittest.main()
