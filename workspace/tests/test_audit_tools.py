"""Tests for typed comparisons, robustness records, and recommendations."""

import importlib
import json
import os
import sys
import unittest
from pathlib import Path

from pydantic import ValidationError

sys.path.insert(0, str(Path(__file__).parent))
import test_research_tools  # noqa: F401  (installs the MCP mock and import path)


class TestAuditTools(unittest.TestCase):
    def setUp(self):
        os.environ["RESEARCH_FIXTURE"] = "task_b.json"
        import server
        self.server = importlib.reload(server)

    def register(self, robustness=True, **changes):
        s = self.server
        comparison = {
            "gene": "Trf", "case_group": "EPC", "reference_group": "EP",
            "per_mouse_values": {"EPC_1": 2.0, "EP_1": 1.0}, "case_mean": 2.0,
            "reference_mean": 1.0, "case_sd": 0.1, "reference_sd": 0.1,
            "effect": 1.0, "t_statistic": 3.0, "p_value": 0.04, **changes}
        return s.register_analysis(
            title="t", sample_ids=["S004", "S006"], experimental_unit="mouse",
            method="m", comparison=s.ExpressionComparison(**comparison),
            robustness=s.RobustnessAssessment(
                batch_effects={"A": 1.5, "B": 0.0},
                leave_one_out_effects={"EPC_1": 0.5}, interpretation="")
            if robustness else None)["analysis_id"]

    def recommend(self, analysis_id, measure, key=None, finding_id="F002"):
        s = self.server
        return s.register_recommendation([s.FindingDecision(
            finding_id=finding_id, action="replicate", rationale="r",
            evidence=[s.EvidenceCitation(
                analysis_id=analysis_id, measure=measure, key=key)])], "summary")

    def test_citations_resolve_to_registered_values(self):
        aid = self.register()
        for measure, key, value in (("p_value", None, 0.04), ("batch_effect", "B", 0.0),
                                    ("leave_one_out_effect", "EPC_1", 0.5)):
            record = self.recommend(aid, measure, key)
            self.assertEqual(record["decisions"][0]["evidence"][0]["value"], value)
        saved = json.loads(self.server.STATE.read_text())["recommendations"]
        self.assertEqual(len(saved), 3)

    def test_unresolvable_citations_rejected(self):
        aid = self.register(robustness=False)
        for args in (("ANL_999", "p_value"), (aid, "batch_effect", "B"),
                     (aid, "p_value", None, "F999")):
            with self.assertRaises(ValueError):
                self.recommend(*args)
        self.assertEqual(json.loads(self.server.STATE.read_text())["recommendations"], [])

    def test_labels_must_be_in_sample_sheet(self):
        for change in ({"per_mouse_values": {"S004": 1.0}}, {"case_group": "XYZ"}):
            with self.assertRaises(ValueError):
                self.register(**change)

    def test_invalid_numbers_and_fields_rejected(self):
        for change in ({"effect": float("nan")}, {"p_value": 1.5}, {"pval": 0.1}):
            with self.assertRaises(ValidationError):
                self.register(**change)

    def test_robustness_requires_comparison(self):
        s = self.server
        with self.assertRaises(ValueError):
            s.register_analysis(
                title="t", sample_ids=["S004"], experimental_unit="mouse", method="m",
                robustness=s.RobustnessAssessment(
                    batch_effects={}, leave_one_out_effects={}, interpretation=""))

    def test_not_supported_status(self):
        self.server.update_finding("F002", "not_supported", "r", [self.register()])
        self.assertEqual(self.server.get_finding("F002")["status"], "not_supported")


if __name__ == "__main__":
    unittest.main()
