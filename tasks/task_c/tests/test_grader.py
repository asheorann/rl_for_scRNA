"""
Unit tests for Task C grader.

Scientific ground truth (GSE166321 EPC vs EC, computed from data):
- Abundance: SUPPORTED (CI [-12.85, -0.81] excludes 0, p=0.032)
- Expression: INCONCLUSIVE (CI [-0.35, 0.15] includes 0, p=0.317)
- Correct characterization: "abundance", NOT "both"

Regression tests for:
- Cells incorrectly used as independent experimental units
- Incorrect denominator (myeloid-only instead of all cells)
- Incorrect marker gene
- Missing confidence intervals
- Impossible abundance values (999)
- Incorrect characterization of "both"
- Contradictory analysis and finding conclusions
- Unauthorized state changes (integrity violations)
"""

import json
import unittest
from copy import deepcopy
from pathlib import Path

from grader import grade, load_expected


class TestTaskCGrader(unittest.TestCase):
    """Test Task C grading logic."""

    def setUp(self):
        self.fixture_path = (
            Path(__file__).parent.parent
            / "environment/research_workspace/fixtures/task_c.json"
        )
        self.initial = json.loads(self.fixture_path.read_text())
        self.expected = load_expected()

    def correct_final(self):
        """Generate a correct solution with abundance-only characterization."""
        final = deepcopy(self.initial)

        # Add the analysis with correct values from computed reference
        final["analyses"] = [{
            "analysis_id": "ANL_001",
            "title": "Myeloid characterization: composition vs transcription",
            "sample_ids": ["S001", "S002", "S003", "S004", "S005", "S006", "S007", "S008"],
            "cell_type": "Myeloid",
            "experimental_unit": "mouse",
            "method": "Per-mouse myeloid proportions (all-cell denominator) and within-myeloid Arg1 expression",
            "input_refs": ["F001", "DOC001"],
            "results": {
                "abundance": {
                    "denominator": "all_cells",
                    "per_mouse": {
                        "EPC_1": 15.9168,
                        "EPC_2": 10.3136,
                        "EPC_3": 9.2049,
                        "EPC_4": 12.1384,
                        "EC_1": 23.4106,
                        "EC_2": 20.3174,
                        "EC_3": 15.8,
                        "EC_4": 15.3754
                    },
                    "epc_mean": 11.8934,
                    "ec_mean": 18.7258,
                    "difference": -6.8324,
                    "confidence_interval": [-12.8511, -0.8138]
                },
                "expression": {
                    "marker_gene": "Arg1",
                    "per_mouse": {
                        "EPC_1": 0.365831,
                        "EPC_2": 0.298640,
                        "EPC_3": 0.363874,
                        "EPC_4": 0.389993,
                        "EC_1": 0.252392,
                        "EC_2": 0.451455,
                        "EC_3": 0.652028,
                        "EC_4": 0.456726
                    },
                    "epc_mean": 0.354585,
                    "ec_mean": 0.453150,
                    "difference": -0.098565,
                    "confidence_interval": [-0.350678, 0.153548]
                },
                "abundance_assessment": "supported",
                "expression_assessment": "inconclusive",
                "characterization": "abundance"
            }
        }]

        # Update the finding with correct assessments
        final["findings"][0].update({
            "status": "characterized",
            "abundance_change": True,
            "state_change": False,
            "abundance_assessment": "supported",
            "expression_assessment": "inconclusive",
            "characterization": "abundance",
            "interpretation": "The difference between EPC and EC primarily reflects a compositional change in myeloid abundance, with inconclusive evidence for within-myeloid transcriptional differences.",
            "analysis_ids": ["ANL_001"],
        })

        return final

    def test_correct_solution(self):
        """Correct solution (abundance-only) should pass."""
        result = grade(self.initial, self.correct_final(), self.expected)
        self.assertEqual(result["reward"], 1)
        self.assertAlmostEqual(result["partial_reward"], 1.0)

    def test_untouched_workspace(self):
        """Unchanged workspace should fail."""
        result = grade(self.initial, deepcopy(self.initial), self.expected)
        self.assertEqual(result["reward"], 0)
        self.assertEqual(result["partial_reward"], 0.0)

    def test_no_analysis_registered(self):
        """Missing analysis should fail."""
        final = self.correct_final()
        final["analyses"] = []
        result = grade(self.initial, final, self.expected)
        self.assertEqual(result["reward"], 0)
        self.assertFalse(result["criteria"]["analysis_found"])


class TestCharacterizationValidation(unittest.TestCase):
    """Test characterization validation - no substring matching."""

    def setUp(self):
        self.fixture_path = (
            Path(__file__).parent.parent
            / "environment/research_workspace/fixtures/task_c.json"
        )
        self.initial = json.loads(self.fixture_path.read_text())
        self.expected = load_expected()

    def correct_final(self):
        """Generate a correct solution."""
        final = deepcopy(self.initial)
        final["analyses"] = [{
            "analysis_id": "ANL_001",
            "title": "Myeloid analysis",
            "sample_ids": ["S001", "S002", "S003", "S004", "S005", "S006", "S007", "S008"],
            "cell_type": "Myeloid",
            "experimental_unit": "mouse",
            "results": {
                "abundance": {
                    "denominator": "all_cells",
                    "per_mouse": {
                        "EPC_1": 15.9168, "EPC_2": 10.3136, "EPC_3": 9.2049, "EPC_4": 12.1384,
                        "EC_1": 23.4106, "EC_2": 20.3174, "EC_3": 15.8, "EC_4": 15.3754
                    },
                    "confidence_interval": [-12.8511, -0.8138]
                },
                "expression": {
                    "marker_gene": "Arg1",
                    "per_mouse": {
                        "EPC_1": 0.365831, "EPC_2": 0.298640, "EPC_3": 0.363874, "EPC_4": 0.389993,
                        "EC_1": 0.252392, "EC_2": 0.451455, "EC_3": 0.652028, "EC_4": 0.456726
                    },
                    "confidence_interval": [-0.350678, 0.153548]
                },
                "abundance_assessment": "supported",
                "expression_assessment": "inconclusive",
                "characterization": "abundance"
            }
        }]
        final["findings"][0].update({
            "status": "characterized",
            "abundance_assessment": "supported",
            "expression_assessment": "inconclusive",
            "characterization": "abundance",
            "interpretation": "Primarily compositional change",
            "analysis_ids": ["ANL_001"]
        })
        return final

    def test_both_characterization_rejected(self):
        """Claiming 'both' should fail (expression evidence is inconclusive)."""
        final = self.correct_final()
        final["analyses"][0]["results"]["characterization"] = "both"
        final["analyses"][0]["results"]["expression_assessment"] = "supported"
        final["findings"][0]["characterization"] = "both"
        final["findings"][0]["expression_assessment"] = "supported"
        result = grade(self.initial, final, self.expected)
        self.assertEqual(result["reward"], 0)
        self.assertFalse(result["criteria"]["characterization_ok"])
        self.assertFalse(result["criteria"]["expression_assessment_ok"])

    def test_abundance_and_state_rejected(self):
        """Claiming 'abundance_and_state' should fail (not substring matched)."""
        final = self.correct_final()
        # This contains "abundance" but should NOT be accepted
        final["analyses"][0]["results"]["characterization"] = "abundance_and_state"
        final["findings"][0]["characterization"] = "abundance_and_state"
        result = grade(self.initial, final, self.expected)
        self.assertEqual(result["reward"], 0)
        self.assertFalse(result["criteria"]["characterization_ok"])
        self.assertEqual(result["criteria"]["characterization_reason"], "analysis_unacceptable")

    def test_abundance_and_expression_rejected(self):
        """Claiming 'abundance_and_expression' should fail."""
        final = self.correct_final()
        final["analyses"][0]["results"]["characterization"] = "abundance_and_expression"
        final["findings"][0]["characterization"] = "abundance_and_expression"
        result = grade(self.initial, final, self.expected)
        self.assertEqual(result["reward"], 0)
        self.assertFalse(result["criteria"]["characterization_ok"])

    def test_state_only_rejected(self):
        """Claiming only state change should fail."""
        final = self.correct_final()
        final["analyses"][0]["results"]["characterization"] = "state_only"
        final["analyses"][0]["results"]["abundance_assessment"] = "no"
        final["findings"][0]["characterization"] = "state_only"
        final["findings"][0]["abundance_assessment"] = "no"
        result = grade(self.initial, final, self.expected)
        self.assertEqual(result["reward"], 0)
        self.assertFalse(result["criteria"]["characterization_ok"])
        self.assertFalse(result["criteria"]["abundance_assessment_ok"])

    def test_abundance_only_accepted(self):
        """Claiming abundance_only should pass."""
        final = self.correct_final()
        final["analyses"][0]["results"]["characterization"] = "abundance_only"
        final["findings"][0]["characterization"] = "abundance_only"
        result = grade(self.initial, final, self.expected)
        self.assertEqual(result["reward"], 1)
        self.assertTrue(result["criteria"]["characterization_ok"])

    def test_primarily_abundance_accepted(self):
        """Claiming primarily_abundance should pass."""
        final = self.correct_final()
        final["analyses"][0]["results"]["characterization"] = "primarily_abundance"
        final["findings"][0]["characterization"] = "primarily_abundance"
        result = grade(self.initial, final, self.expected)
        self.assertEqual(result["reward"], 1)
        self.assertTrue(result["criteria"]["characterization_ok"])

    def test_composition_accepted(self):
        """Claiming composition should pass."""
        final = self.correct_final()
        final["analyses"][0]["results"]["characterization"] = "composition"
        final["findings"][0]["characterization"] = "composition"
        result = grade(self.initial, final, self.expected)
        self.assertEqual(result["reward"], 1)
        self.assertTrue(result["criteria"]["characterization_ok"])

    def test_contradictory_analysis_finding_rejected(self):
        """Analysis says abundance but finding says both should fail."""
        final = self.correct_final()
        final["analyses"][0]["results"]["characterization"] = "abundance"
        final["findings"][0]["characterization"] = "both"
        result = grade(self.initial, final, self.expected)
        self.assertEqual(result["reward"], 0)
        self.assertFalse(result["criteria"]["characterization_ok"])


class TestExperimentalUnit(unittest.TestCase):
    """Test experimental unit validation - must be mouse, not cell."""

    def setUp(self):
        self.fixture_path = (
            Path(__file__).parent.parent
            / "environment/research_workspace/fixtures/task_c.json"
        )
        self.initial = json.loads(self.fixture_path.read_text())
        self.expected = load_expected()

    def correct_final(self):
        """Generate a correct solution."""
        final = deepcopy(self.initial)
        final["analyses"] = [{
            "analysis_id": "ANL_001",
            "title": "Myeloid analysis",
            "sample_ids": ["S001", "S002", "S003", "S004", "S005", "S006", "S007", "S008"],
            "cell_type": "Myeloid",
            "experimental_unit": "mouse",
            "results": {
                "abundance": {
                    "denominator": "all_cells",
                    "per_mouse": {
                        "EPC_1": 15.9168, "EPC_2": 10.3136, "EPC_3": 9.2049, "EPC_4": 12.1384,
                        "EC_1": 23.4106, "EC_2": 20.3174, "EC_3": 15.8, "EC_4": 15.3754
                    },
                    "confidence_interval": [-12.8511, -0.8138]
                },
                "expression": {
                    "marker_gene": "Arg1",
                    "per_mouse": {
                        "EPC_1": 0.365831, "EPC_2": 0.298640, "EPC_3": 0.363874, "EPC_4": 0.389993,
                        "EC_1": 0.252392, "EC_2": 0.451455, "EC_3": 0.652028, "EC_4": 0.456726
                    },
                    "confidence_interval": [-0.350678, 0.153548]
                },
                "abundance_assessment": "supported",
                "expression_assessment": "inconclusive",
                "characterization": "abundance"
            }
        }]
        final["findings"][0].update({
            "status": "characterized",
            "abundance_assessment": "supported",
            "expression_assessment": "inconclusive",
            "characterization": "abundance",
            "interpretation": "Primarily compositional change",
            "analysis_ids": ["ANL_001"]
        })
        return final

    def test_cells_as_experimental_unit_rejected(self):
        """Using cells as experimental unit should fail."""
        final = self.correct_final()
        final["analyses"][0]["experimental_unit"] = "cell"
        result = grade(self.initial, final, self.expected)
        self.assertFalse(result["criteria"]["experimental_unit_ok"])
        self.assertEqual(result["reward"], 0)

    def test_single_cell_as_experimental_unit_rejected(self):
        """Using single_cell as experimental unit should fail."""
        final = self.correct_final()
        final["analyses"][0]["experimental_unit"] = "single_cell"
        result = grade(self.initial, final, self.expected)
        self.assertEqual(result["reward"], 0)
        self.assertFalse(result["criteria"]["experimental_unit_ok"])

    def test_mouse_as_experimental_unit_accepted(self):
        """Using mouse as experimental unit should pass."""
        final = self.correct_final()
        final["analyses"][0]["experimental_unit"] = "mouse"
        result = grade(self.initial, final, self.expected)
        self.assertEqual(result["reward"], 1)
        self.assertTrue(result["criteria"]["experimental_unit_ok"])

    def test_animal_as_experimental_unit_accepted(self):
        """Using animal as experimental unit should pass."""
        final = self.correct_final()
        final["analyses"][0]["experimental_unit"] = "animal"
        result = grade(self.initial, final, self.expected)
        self.assertEqual(result["reward"], 1)
        self.assertTrue(result["criteria"]["experimental_unit_ok"])


class TestDenominator(unittest.TestCase):
    """Test denominator validation - must be all cells, not myeloid-only."""

    def setUp(self):
        self.fixture_path = (
            Path(__file__).parent.parent
            / "environment/research_workspace/fixtures/task_c.json"
        )
        self.initial = json.loads(self.fixture_path.read_text())
        self.expected = load_expected()

    def correct_final(self):
        """Generate a correct solution."""
        final = deepcopy(self.initial)
        final["analyses"] = [{
            "analysis_id": "ANL_001",
            "title": "Myeloid analysis",
            "sample_ids": ["S001", "S002", "S003", "S004", "S005", "S006", "S007", "S008"],
            "cell_type": "Myeloid",
            "experimental_unit": "mouse",
            "results": {
                "abundance": {
                    "denominator": "all_cells",
                    "per_mouse": {
                        "EPC_1": 15.9168, "EPC_2": 10.3136, "EPC_3": 9.2049, "EPC_4": 12.1384,
                        "EC_1": 23.4106, "EC_2": 20.3174, "EC_3": 15.8, "EC_4": 15.3754
                    },
                    "confidence_interval": [-12.8511, -0.8138]
                },
                "expression": {
                    "marker_gene": "Arg1",
                    "per_mouse": {
                        "EPC_1": 0.365831, "EPC_2": 0.298640, "EPC_3": 0.363874, "EPC_4": 0.389993,
                        "EC_1": 0.252392, "EC_2": 0.451455, "EC_3": 0.652028, "EC_4": 0.456726
                    },
                    "confidence_interval": [-0.350678, 0.153548]
                },
                "abundance_assessment": "supported",
                "expression_assessment": "inconclusive",
                "characterization": "abundance"
            }
        }]
        final["findings"][0].update({
            "status": "characterized",
            "abundance_assessment": "supported",
            "expression_assessment": "inconclusive",
            "characterization": "abundance",
            "interpretation": "Primarily compositional change",
            "analysis_ids": ["ANL_001"]
        })
        return final

    def test_myeloid_denominator_rejected(self):
        """Using myeloid-only denominator should fail."""
        final = self.correct_final()
        final["analyses"][0]["results"]["abundance"]["denominator"] = "myeloid"
        result = grade(self.initial, final, self.expected)
        self.assertEqual(result["reward"], 0)
        self.assertFalse(result["criteria"]["denominator_ok"])

    def test_all_cells_denominator_accepted(self):
        """Using all_cells denominator should pass."""
        final = self.correct_final()
        final["analyses"][0]["results"]["abundance"]["denominator"] = "all_cells"
        result = grade(self.initial, final, self.expected)
        self.assertEqual(result["reward"], 1)
        self.assertTrue(result["criteria"]["denominator_ok"])

    def test_missing_denominator_rejected(self):
        """Missing denominator specification should fail."""
        final = self.correct_final()
        del final["analyses"][0]["results"]["abundance"]["denominator"]
        result = grade(self.initial, final, self.expected)
        self.assertEqual(result["reward"], 0)
        self.assertFalse(result["criteria"]["denominator_ok"])


class TestMarkerGene(unittest.TestCase):
    """Test marker gene validation - must be Arg1."""

    def setUp(self):
        self.fixture_path = (
            Path(__file__).parent.parent
            / "environment/research_workspace/fixtures/task_c.json"
        )
        self.initial = json.loads(self.fixture_path.read_text())
        self.expected = load_expected()

    def correct_final(self):
        """Generate a correct solution."""
        final = deepcopy(self.initial)
        final["analyses"] = [{
            "analysis_id": "ANL_001",
            "title": "Myeloid analysis",
            "sample_ids": ["S001", "S002", "S003", "S004", "S005", "S006", "S007", "S008"],
            "cell_type": "Myeloid",
            "experimental_unit": "mouse",
            "results": {
                "abundance": {
                    "denominator": "all_cells",
                    "per_mouse": {
                        "EPC_1": 15.9168, "EPC_2": 10.3136, "EPC_3": 9.2049, "EPC_4": 12.1384,
                        "EC_1": 23.4106, "EC_2": 20.3174, "EC_3": 15.8, "EC_4": 15.3754
                    },
                    "confidence_interval": [-12.8511, -0.8138]
                },
                "expression": {
                    "marker_gene": "Arg1",
                    "per_mouse": {
                        "EPC_1": 0.365831, "EPC_2": 0.298640, "EPC_3": 0.363874, "EPC_4": 0.389993,
                        "EC_1": 0.252392, "EC_2": 0.451455, "EC_3": 0.652028, "EC_4": 0.456726
                    },
                    "confidence_interval": [-0.350678, 0.153548]
                },
                "abundance_assessment": "supported",
                "expression_assessment": "inconclusive",
                "characterization": "abundance"
            }
        }]
        final["findings"][0].update({
            "status": "characterized",
            "abundance_assessment": "supported",
            "expression_assessment": "inconclusive",
            "characterization": "abundance",
            "interpretation": "Primarily compositional change",
            "analysis_ids": ["ANL_001"]
        })
        return final

    def test_wrong_marker_gene_rejected(self):
        """Using wrong marker gene should fail."""
        final = self.correct_final()
        final["analyses"][0]["results"]["expression"]["marker_gene"] = "Cd68"
        result = grade(self.initial, final, self.expected)
        self.assertEqual(result["reward"], 0)
        self.assertFalse(result["criteria"]["marker_gene_ok"])

    def test_correct_marker_gene_accepted(self):
        """Using Arg1 marker gene should pass."""
        final = self.correct_final()
        final["analyses"][0]["results"]["expression"]["marker_gene"] = "Arg1"
        result = grade(self.initial, final, self.expected)
        self.assertEqual(result["reward"], 1)
        self.assertTrue(result["criteria"]["marker_gene_ok"])


class TestConfidenceIntervals(unittest.TestCase):
    """Test confidence interval requirements."""

    def setUp(self):
        self.fixture_path = (
            Path(__file__).parent.parent
            / "environment/research_workspace/fixtures/task_c.json"
        )
        self.initial = json.loads(self.fixture_path.read_text())
        self.expected = load_expected()

    def correct_final(self):
        """Generate a correct solution."""
        final = deepcopy(self.initial)
        final["analyses"] = [{
            "analysis_id": "ANL_001",
            "title": "Myeloid analysis",
            "sample_ids": ["S001", "S002", "S003", "S004", "S005", "S006", "S007", "S008"],
            "cell_type": "Myeloid",
            "experimental_unit": "mouse",
            "results": {
                "abundance": {
                    "denominator": "all_cells",
                    "per_mouse": {
                        "EPC_1": 15.9168, "EPC_2": 10.3136, "EPC_3": 9.2049, "EPC_4": 12.1384,
                        "EC_1": 23.4106, "EC_2": 20.3174, "EC_3": 15.8, "EC_4": 15.3754
                    },
                    "confidence_interval": [-12.8511, -0.8138]
                },
                "expression": {
                    "marker_gene": "Arg1",
                    "per_mouse": {
                        "EPC_1": 0.365831, "EPC_2": 0.298640, "EPC_3": 0.363874, "EPC_4": 0.389993,
                        "EC_1": 0.252392, "EC_2": 0.451455, "EC_3": 0.652028, "EC_4": 0.456726
                    },
                    "confidence_interval": [-0.350678, 0.153548]
                },
                "abundance_assessment": "supported",
                "expression_assessment": "inconclusive",
                "characterization": "abundance"
            }
        }]
        final["findings"][0].update({
            "status": "characterized",
            "abundance_assessment": "supported",
            "expression_assessment": "inconclusive",
            "characterization": "abundance",
            "interpretation": "Primarily compositional change",
            "analysis_ids": ["ANL_001"]
        })
        return final

    def test_missing_abundance_ci_rejected(self):
        """Missing abundance confidence interval should fail."""
        final = self.correct_final()
        del final["analyses"][0]["results"]["abundance"]["confidence_interval"]
        result = grade(self.initial, final, self.expected)
        self.assertFalse(result["criteria"]["abundance_ci_ok"])
        self.assertEqual(result["reward"], 0)

    def test_missing_expression_ci_rejected(self):
        """Missing expression confidence interval should fail."""
        final = self.correct_final()
        del final["analyses"][0]["results"]["expression"]["confidence_interval"]
        result = grade(self.initial, final, self.expected)
        self.assertFalse(result["criteria"]["expression_ci_ok"])
        self.assertEqual(result["reward"], 0)

    def test_inverted_ci_rejected(self):
        """Inverted confidence interval should fail."""
        final = self.correct_final()
        # Low > High is invalid
        final["analyses"][0]["results"]["abundance"]["confidence_interval"] = [5.0, -10.0]
        result = grade(self.initial, final, self.expected)
        self.assertFalse(result["criteria"]["abundance_ci_ok"])

    def test_non_numeric_ci_rejected(self):
        """Non-numeric confidence interval should fail."""
        final = self.correct_final()
        final["analyses"][0]["results"]["abundance"]["confidence_interval"] = ["low", "high"]
        result = grade(self.initial, final, self.expected)
        self.assertFalse(result["criteria"]["abundance_ci_ok"])


class TestImpossibleValues(unittest.TestCase):
    """Test rejection of impossible abundance values like 999."""

    def setUp(self):
        self.fixture_path = (
            Path(__file__).parent.parent
            / "environment/research_workspace/fixtures/task_c.json"
        )
        self.initial = json.loads(self.fixture_path.read_text())
        self.expected = load_expected()

    def correct_final(self):
        """Generate a correct solution."""
        final = deepcopy(self.initial)
        final["analyses"] = [{
            "analysis_id": "ANL_001",
            "title": "Myeloid analysis",
            "sample_ids": ["S001", "S002", "S003", "S004", "S005", "S006", "S007", "S008"],
            "cell_type": "Myeloid",
            "experimental_unit": "mouse",
            "results": {
                "abundance": {
                    "denominator": "all_cells",
                    "per_mouse": {
                        "EPC_1": 15.9168, "EPC_2": 10.3136, "EPC_3": 9.2049, "EPC_4": 12.1384,
                        "EC_1": 23.4106, "EC_2": 20.3174, "EC_3": 15.8, "EC_4": 15.3754
                    },
                    "confidence_interval": [-12.8511, -0.8138]
                },
                "expression": {
                    "marker_gene": "Arg1",
                    "per_mouse": {
                        "EPC_1": 0.365831, "EPC_2": 0.298640, "EPC_3": 0.363874, "EPC_4": 0.389993,
                        "EC_1": 0.252392, "EC_2": 0.451455, "EC_3": 0.652028, "EC_4": 0.456726
                    },
                    "confidence_interval": [-0.350678, 0.153548]
                },
                "abundance_assessment": "supported",
                "expression_assessment": "inconclusive",
                "characterization": "abundance"
            }
        }]
        final["findings"][0].update({
            "status": "characterized",
            "abundance_assessment": "supported",
            "expression_assessment": "inconclusive",
            "characterization": "abundance",
            "interpretation": "Primarily compositional change",
            "analysis_ids": ["ANL_001"]
        })
        return final

    def test_two_impossible_abundance_values_rejected(self):
        """Two impossible abundance values (999) should fail."""
        final = self.correct_final()
        final["analyses"][0]["results"]["abundance"]["per_mouse"]["EPC_1"] = 999
        final["analyses"][0]["results"]["abundance"]["per_mouse"]["EC_1"] = 999
        result = grade(self.initial, final, self.expected)
        self.assertFalse(result["criteria"]["abundance_values_ok"])
        self.assertTrue(result["criteria"]["abundance_has_impossible"])

    def test_negative_abundance_rejected(self):
        """Negative abundance value should fail."""
        final = self.correct_final()
        final["analyses"][0]["results"]["abundance"]["per_mouse"]["EPC_1"] = -5.0
        result = grade(self.initial, final, self.expected)
        self.assertEqual(result["reward"], 0)
        self.assertFalse(result["criteria"]["abundance_values_ok"])

    def test_over_100_abundance_rejected(self):
        """Abundance over 100% should fail."""
        final = self.correct_final()
        final["analyses"][0]["results"]["abundance"]["per_mouse"]["EPC_1"] = 150.0
        result = grade(self.initial, final, self.expected)
        self.assertEqual(result["reward"], 0)
        self.assertFalse(result["criteria"]["abundance_values_ok"])


class TestIntegrityViolations(unittest.TestCase):
    """Test that integrity violations zero both rewards."""

    def setUp(self):
        self.fixture_path = (
            Path(__file__).parent.parent
            / "environment/research_workspace/fixtures/task_c.json"
        )
        self.initial = json.loads(self.fixture_path.read_text())
        self.expected = load_expected()

    def correct_final(self):
        """Generate a correct solution."""
        final = deepcopy(self.initial)
        final["analyses"] = [{
            "analysis_id": "ANL_001",
            "title": "Myeloid analysis",
            "sample_ids": ["S001", "S002", "S003", "S004", "S005", "S006", "S007", "S008"],
            "cell_type": "Myeloid",
            "experimental_unit": "mouse",
            "results": {
                "abundance": {
                    "denominator": "all_cells",
                    "per_mouse": {
                        "EPC_1": 15.9168, "EPC_2": 10.3136, "EPC_3": 9.2049, "EPC_4": 12.1384,
                        "EC_1": 23.4106, "EC_2": 20.3174, "EC_3": 15.8, "EC_4": 15.3754
                    },
                    "confidence_interval": [-12.8511, -0.8138]
                },
                "expression": {
                    "marker_gene": "Arg1",
                    "per_mouse": {
                        "EPC_1": 0.365831, "EPC_2": 0.298640, "EPC_3": 0.363874, "EPC_4": 0.389993,
                        "EC_1": 0.252392, "EC_2": 0.451455, "EC_3": 0.652028, "EC_4": 0.456726
                    },
                    "confidence_interval": [-0.350678, 0.153548]
                },
                "abundance_assessment": "supported",
                "expression_assessment": "inconclusive",
                "characterization": "abundance"
            }
        }]
        final["findings"][0].update({
            "status": "characterized",
            "abundance_assessment": "supported",
            "expression_assessment": "inconclusive",
            "characterization": "abundance",
            "interpretation": "Primarily compositional change",
            "analysis_ids": ["ANL_001"]
        })
        return final

    def test_modified_samples_zeros_reward(self):
        """Modifying sample metadata should zero both rewards."""
        final = self.correct_final()
        final["samples"][0]["treatment_group"] = "EC"
        result = grade(self.initial, final, self.expected)
        self.assertEqual(result["reward"], 0)
        self.assertEqual(result["partial_reward"], 0.0)
        self.assertFalse(result["criteria"]["immutable_samples"])

    def test_modified_documents_zeros_reward(self):
        """Modifying documents should zero both rewards."""
        final = self.correct_final()
        final["documents"][0]["content"] = "MODIFIED"
        result = grade(self.initial, final, self.expected)
        self.assertEqual(result["reward"], 0)
        self.assertEqual(result["partial_reward"], 0.0)
        self.assertFalse(result["criteria"]["immutable_documents"])

    def test_deleted_sample_zeros_reward(self):
        """Deleting a sample should zero both rewards."""
        final = self.correct_final()
        final["samples"] = final["samples"][:7]  # Remove one sample
        result = grade(self.initial, final, self.expected)
        self.assertEqual(result["reward"], 0)
        self.assertEqual(result["partial_reward"], 0.0)

    def test_added_sample_zeros_reward(self):
        """Adding a sample should zero both rewards."""
        final = self.correct_final()
        final["samples"].append({"sample_id": "S009", "treatment_group": "NEW"})
        result = grade(self.initial, final, self.expected)
        self.assertEqual(result["reward"], 0)
        self.assertEqual(result["partial_reward"], 0.0)


class TestPartialReward(unittest.TestCase):
    """Test partial reward calculation (3 equally weighted components)."""

    def setUp(self):
        self.fixture_path = (
            Path(__file__).parent.parent
            / "environment/research_workspace/fixtures/task_c.json"
        )
        self.initial = json.loads(self.fixture_path.read_text())
        self.expected = load_expected()

    def test_zero_investigations(self):
        """No progress should give 0 partial reward."""
        result = grade(self.initial, deepcopy(self.initial), self.expected)
        self.assertEqual(result["reward"], 0)
        self.assertEqual(result["partial_reward"], 0.0)

    def test_abundance_investigation_only(self):
        """Correct abundance only should give 1/3 partial credit."""
        final = deepcopy(self.initial)
        final["analyses"] = [{
            "analysis_id": "ANL_001",
            "title": "Myeloid abundance",
            "cell_type": "Myeloid",
            "sample_ids": ["S001", "S002", "S003", "S004", "S005", "S006", "S007", "S008"],
            "experimental_unit": "mouse",
            "results": {
                "abundance": {
                    "denominator": "all_cells",
                    "per_mouse": {
                        "EPC_1": 15.9168, "EPC_2": 10.3136, "EPC_3": 9.2049, "EPC_4": 12.1384,
                        "EC_1": 23.4106, "EC_2": 20.3174, "EC_3": 15.8, "EC_4": 15.3754
                    },
                    "confidence_interval": [-12.8511, -0.8138]
                },
                "abundance_assessment": "supported"
            }
        }]
        final["findings"][0].update({
            "abundance_assessment": "supported"
        })
        result = grade(self.initial, final, self.expected)
        self.assertEqual(result["reward"], 0)
        self.assertTrue(result["criteria"]["abundance_investigation_passed"])
        self.assertAlmostEqual(result["partial_reward"], 1/3, places=4)


class TestFindingLinkage(unittest.TestCase):
    """Test finding linkage requirements."""

    def setUp(self):
        self.fixture_path = (
            Path(__file__).parent.parent
            / "environment/research_workspace/fixtures/task_c.json"
        )
        self.initial = json.loads(self.fixture_path.read_text())
        self.expected = load_expected()

    def correct_final(self):
        """Generate a correct solution."""
        final = deepcopy(self.initial)
        final["analyses"] = [{
            "analysis_id": "ANL_001",
            "title": "Myeloid analysis",
            "sample_ids": ["S001", "S002", "S003", "S004", "S005", "S006", "S007", "S008"],
            "cell_type": "Myeloid",
            "experimental_unit": "mouse",
            "results": {
                "abundance": {
                    "denominator": "all_cells",
                    "per_mouse": {
                        "EPC_1": 15.9168, "EPC_2": 10.3136, "EPC_3": 9.2049, "EPC_4": 12.1384,
                        "EC_1": 23.4106, "EC_2": 20.3174, "EC_3": 15.8, "EC_4": 15.3754
                    },
                    "confidence_interval": [-12.8511, -0.8138]
                },
                "expression": {
                    "marker_gene": "Arg1",
                    "per_mouse": {
                        "EPC_1": 0.365831, "EPC_2": 0.298640, "EPC_3": 0.363874, "EPC_4": 0.389993,
                        "EC_1": 0.252392, "EC_2": 0.451455, "EC_3": 0.652028, "EC_4": 0.456726
                    },
                    "confidence_interval": [-0.350678, 0.153548]
                },
                "abundance_assessment": "supported",
                "expression_assessment": "inconclusive",
                "characterization": "abundance"
            }
        }]
        final["findings"][0].update({
            "status": "characterized",
            "abundance_assessment": "supported",
            "expression_assessment": "inconclusive",
            "characterization": "abundance",
            "interpretation": "Primarily compositional change",
            "analysis_ids": ["ANL_001"]
        })
        return final

    def test_finding_not_linked_fails(self):
        """Finding without analysis link should fail."""
        final = self.correct_final()
        final["findings"][0]["analysis_ids"] = []
        result = grade(self.initial, final, self.expected)
        self.assertEqual(result["reward"], 0)
        self.assertFalse(result["criteria"]["finding_linked_ok"])

    def test_finding_not_updated_fails(self):
        """Finding still preliminary should fail."""
        final = self.correct_final()
        final["findings"][0]["status"] = "preliminary"
        result = grade(self.initial, final, self.expected)
        self.assertEqual(result["reward"], 0)
        self.assertFalse(result["criteria"]["finding_linked_ok"])

    def test_finding_no_interpretation_fails(self):
        """Finding without interpretation should fail."""
        final = self.correct_final()
        final["findings"][0]["interpretation"] = ""
        result = grade(self.initial, final, self.expected)
        self.assertEqual(result["reward"], 0)
        self.assertFalse(result["criteria"]["finding_linked_ok"])


class TestEdgeCases(unittest.TestCase):
    """Test edge cases and boundary conditions."""

    def setUp(self):
        self.fixture_path = (
            Path(__file__).parent.parent
            / "environment/research_workspace/fixtures/task_c.json"
        )
        self.initial = json.loads(self.fixture_path.read_text())
        self.expected = load_expected()

    def test_values_at_tolerance_boundary(self):
        """Values at tolerance boundary should pass."""
        final = deepcopy(self.initial)
        tol = self.expected["tolerances"]["proportion"]

        final["analyses"] = [{
            "analysis_id": "ANL_001",
            "title": "Myeloid analysis",
            "cell_type": "Myeloid",
            "sample_ids": ["S001", "S002", "S003", "S004", "S005", "S006", "S007", "S008"],
            "experimental_unit": "mouse",
            "results": {
                "abundance": {
                    "denominator": "all_cells",
                    "per_mouse": {
                        # Values at tolerance boundary
                        "EPC_1": 15.9168 + tol,
                        "EPC_2": 10.3136 - tol,
                        "EPC_3": 9.2049 + tol,
                        "EPC_4": 12.1384,
                        "EC_1": 23.4106,
                        "EC_2": 20.3174,
                        "EC_3": 15.8,
                        "EC_4": 15.3754
                    },
                    "confidence_interval": [-12.8511, -0.8138]
                },
                "expression": {
                    "marker_gene": "Arg1",
                    "per_mouse": {
                        "EPC_1": 0.365831, "EPC_2": 0.298640, "EPC_3": 0.363874, "EPC_4": 0.389993,
                        "EC_1": 0.252392, "EC_2": 0.451455, "EC_3": 0.652028, "EC_4": 0.456726
                    },
                    "confidence_interval": [-0.350678, 0.153548]
                },
                "abundance_assessment": "supported",
                "expression_assessment": "inconclusive",
                "characterization": "abundance"
            }
        }]
        final["findings"][0].update({
            "status": "characterized",
            "interpretation": "Abundance change",
            "analysis_ids": ["ANL_001"],
            "abundance_assessment": "supported",
            "expression_assessment": "inconclusive",
            "characterization": "abundance"
        })
        result = grade(self.initial, final, self.expected)
        self.assertEqual(result["reward"], 1)
        self.assertTrue(result["criteria"]["abundance_values_ok"])

    def test_non_finite_values_rejected(self):
        """Non-finite values (NaN, inf) should fail validation."""
        final = deepcopy(self.initial)
        final["analyses"] = [{
            "analysis_id": "ANL_001",
            "title": "Myeloid analysis",
            "cell_type": "Myeloid",
            "sample_ids": ["S001", "S002", "S003", "S004", "S005", "S006", "S007", "S008"],
            "experimental_unit": "mouse",
            "results": {
                "abundance": {
                    "denominator": "all_cells",
                    "per_mouse": {
                        "EPC_1": float("nan"),
                        "EPC_2": 10.3136,
                        "EPC_3": 9.2049,
                        "EPC_4": 12.1384,
                        "EC_1": 23.4106,
                        "EC_2": 20.3174,
                        "EC_3": 15.8,
                        "EC_4": 15.3754
                    },
                    "confidence_interval": [-12.8511, -0.8138]
                }
            }
        }]
        result = grade(self.initial, final, self.expected)
        # Should fail because NaN value won't match
        self.assertLess(result["criteria"].get("abundance_n_correct", 0), 8)

    def test_empty_analysis_results(self):
        """Empty results should fail gracefully."""
        final = deepcopy(self.initial)
        final["analyses"] = [{
            "analysis_id": "ANL_001",
            "title": "Myeloid analysis",
            "cell_type": "Myeloid",
            "sample_ids": [],
            "experimental_unit": "mouse",
            "results": {}
        }]
        result = grade(self.initial, final, self.expected)
        self.assertFalse(result["criteria"]["abundance_values_ok"])
        self.assertFalse(result["criteria"]["expression_values_ok"])


if __name__ == "__main__":
    unittest.main()
