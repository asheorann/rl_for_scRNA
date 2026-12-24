"""
Tests for shared research-record tools (Tasks B and C).

Tests cover:
- register_analysis: valid/invalid sample IDs, structured results, non-finite rejection
- get_analysis: valid/invalid analysis IDs
- update_finding: valid/invalid finding/analysis IDs
- get_dataset_schema: schema extraction without statistics
- fetch_expression: bounded data export with validation
- Configurable fixture selection
- Audit logging for successful and rejected writes
"""

import json
import math
import os
import shutil
import sys
import unittest
from pathlib import Path
from unittest.mock import MagicMock, patch

# Add workspace to path for imports
WORKSPACE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(WORKSPACE))

# Mock MCP before importing server
mock_mcp_module = MagicMock()
mock_fastmcp = MagicMock()
mock_fastmcp.tool = lambda: lambda f: f  # Decorator that returns function unchanged
mock_mcp_module.server.fastmcp.FastMCP = lambda *args, **kwargs: mock_fastmcp
sys.modules["mcp"] = mock_mcp_module
sys.modules["mcp.server"] = mock_mcp_module.server
sys.modules["mcp.server.fastmcp"] = mock_mcp_module.server.fastmcp


class TestResearchTools(unittest.TestCase):
    """Test suite for research record tools."""

    def setUp(self):
        """Reset state before each test."""
        # Set fixture BEFORE importing/reloading
        os.environ["RESEARCH_FIXTURE"] = "test_bc.json"

        # Reload module to pick up fixture change and reset state
        import importlib
        if "server" in sys.modules:
            importlib.reload(sys.modules["server"])
        import server
        self.server = server

        # Clear audit log
        self.server.AUDIT.write_text("")

    def tearDown(self):
        """Clean up after each test."""
        pass  # Keep fixture set for next test in this class

    # --- register_analysis tests ---

    def test_register_analysis_valid(self):
        """Register analysis with valid sample IDs succeeds."""
        from server import register_analysis, NumericalResult

        result = register_analysis(
            title="Test differential expression",
            sample_ids=["TS001", "TS002", "TS003"],
            experimental_unit="mouse",
            method="Pseudobulk DESeq2",
            input_refs=["DOC001"],
            results=[
                NumericalResult(
                    metric="log2FC",
                    value=1.5,
                    unit="log2",
                    p_value=0.001
                )
            ],
        )

        self.assertEqual(result["analysis_id"], "ANL_001")
        self.assertEqual(result["title"], "Test differential expression")
        self.assertEqual(len(result["sample_ids"]), 3)
        self.assertEqual(len(result["results"]), 1)
        self.assertIn("created_at", result)

    def test_register_analysis_generates_sequential_ids(self):
        """Sequential analysis IDs are generated correctly."""
        from server import register_analysis

        r1 = register_analysis(
            title="First analysis",
            sample_ids=["TS001"],
            experimental_unit="sample",
            method="Method A",
        )
        self.assertEqual(r1["analysis_id"], "ANL_001")

        r2 = register_analysis(
            title="Second analysis",
            sample_ids=["TS002"],
            experimental_unit="sample",
            method="Method B",
        )
        self.assertEqual(r2["analysis_id"], "ANL_002")

        r3 = register_analysis(
            title="Third analysis",
            sample_ids=["TS003"],
            experimental_unit="sample",
            method="Method C",
        )
        self.assertEqual(r3["analysis_id"], "ANL_003")

    def test_register_analysis_invalid_sample_id(self):
        """Register analysis with invalid sample ID raises ValueError."""
        from server import register_analysis

        with self.assertRaises(ValueError) as ctx:
            register_analysis(
                title="Bad analysis",
                sample_ids=["TS001", "INVALID_SAMPLE"],
                experimental_unit="mouse",
                method="Test method",
            )

        self.assertIn("INVALID_SAMPLE", str(ctx.exception))

    def test_register_analysis_audits_rejection(self):
        """Rejected registration is audited."""
        from server import register_analysis, AUDIT

        try:
            register_analysis(
                title="Bad analysis",
                sample_ids=["NONEXISTENT"],
                experimental_unit="mouse",
                method="Test",
            )
        except ValueError:
            pass

        audit_lines = AUDIT.read_text().strip().split("\n")
        last_entry = json.loads(audit_lines[-1])

        self.assertEqual(last_entry["tool"], "register_analysis")
        self.assertEqual(last_entry["arguments"]["outcome"], "rejected")
        self.assertIn("NONEXISTENT", last_entry["arguments"]["unknown_ids"])

    def test_register_analysis_structured_results(self):
        """Structured numerical results are stored correctly."""
        from server import register_analysis, NumericalResult

        result = register_analysis(
            title="Stats analysis",
            sample_ids=["TS001", "TS002"],
            experimental_unit="mouse",
            method="Statistical test",
            results=[
                NumericalResult(
                    metric="mean_expression",
                    value=5.23,
                    unit="TPM",
                    confidence_interval=[4.5, 6.0],
                    p_value=0.023,
                    additional={"test_type": "t-test"}
                ),
                NumericalResult(
                    metric="fold_change",
                    value=2.1,
                ),
            ],
        )

        self.assertEqual(len(result["results"]), 2)
        self.assertEqual(result["results"][0]["metric"], "mean_expression")
        self.assertEqual(result["results"][0]["value"], 5.23)
        self.assertEqual(result["results"][0]["confidence_interval"], [4.5, 6.0])
        self.assertEqual(result["results"][1]["metric"], "fold_change")

    # --- get_analysis tests ---

    def test_get_analysis_valid(self):
        """Get analysis with valid ID succeeds."""
        from server import register_analysis, get_analysis

        # First register an analysis
        registered = register_analysis(
            title="Retrievable analysis",
            sample_ids=["TS001"],
            experimental_unit="sample",
            method="Test",
        )

        # Then retrieve it
        retrieved = get_analysis(registered["analysis_id"])

        self.assertEqual(retrieved["analysis_id"], registered["analysis_id"])
        self.assertEqual(retrieved["title"], "Retrievable analysis")

    def test_get_analysis_invalid_id(self):
        """Get analysis with invalid ID raises ValueError."""
        from server import get_analysis

        with self.assertRaises(ValueError) as ctx:
            get_analysis("ANL_NONEXISTENT")

        self.assertIn("ANL_NONEXISTENT", str(ctx.exception))

    # --- list_analyses tests ---

    def test_list_analyses_empty(self):
        """List analyses returns empty list initially."""
        from server import list_analyses

        result = list_analyses()
        self.assertEqual(result, [])

    def test_list_analyses_after_registration(self):
        """List analyses returns registered analyses."""
        from server import register_analysis, list_analyses

        register_analysis(
            title="Analysis 1",
            sample_ids=["TS001"],
            experimental_unit="sample",
            method="Method 1",
        )
        register_analysis(
            title="Analysis 2",
            sample_ids=["TS002"],
            experimental_unit="sample",
            method="Method 2",
        )

        result = list_analyses()
        self.assertEqual(len(result), 2)

    # --- update_finding tests ---

    def test_update_finding_valid(self):
        """Update finding with valid ID succeeds."""
        from server import update_finding

        result = update_finding(
            finding_id="F001",
            status="supported",
            rationale="Evidence supports this finding",
            analysis_ids=[],
            evidence_refs=["REF001"],
            follow_up="Validate in independent cohort",
        )

        self.assertEqual(result["finding_id"], "F001")
        self.assertEqual(result["status"], "supported")
        self.assertEqual(result["rationale"], "Evidence supports this finding")
        self.assertIn("updated_at", result)

    def test_update_finding_with_analysis_refs(self):
        """Update finding with valid analysis references."""
        from server import register_analysis, update_finding

        # First create an analysis
        analysis = register_analysis(
            title="Supporting analysis",
            sample_ids=["TS001", "TS002"],
            experimental_unit="mouse",
            method="Test method",
        )

        # Then update finding with that analysis
        result = update_finding(
            finding_id="F001",
            status="supported",
            rationale="Analysis confirms finding",
            analysis_ids=[analysis["analysis_id"]],
        )

        self.assertEqual(result["analysis_ids"], [analysis["analysis_id"]])

    def test_update_finding_invalid_finding_id(self):
        """Update finding with invalid finding ID raises ValueError."""
        from server import update_finding

        with self.assertRaises(ValueError) as ctx:
            update_finding(
                finding_id="F_NONEXISTENT",
                status="preliminary",
                rationale="Test",
            )

        self.assertIn("F_NONEXISTENT", str(ctx.exception))

    def test_update_finding_invalid_analysis_id(self):
        """Update finding with invalid analysis ID raises ValueError."""
        from server import update_finding

        with self.assertRaises(ValueError) as ctx:
            update_finding(
                finding_id="F001",
                status="supported",
                rationale="Test",
                analysis_ids=["ANL_NONEXISTENT"],
            )

        self.assertIn("ANL_NONEXISTENT", str(ctx.exception))

    def test_update_finding_audits_rejection(self):
        """Rejected finding update is audited."""
        from server import update_finding, AUDIT

        try:
            update_finding(
                finding_id="F_BAD",
                status="preliminary",
                rationale="Test",
            )
        except ValueError:
            pass

        audit_lines = AUDIT.read_text().strip().split("\n")
        last_entry = json.loads(audit_lines[-1])

        self.assertEqual(last_entry["tool"], "update_finding")
        self.assertEqual(last_entry["arguments"]["outcome"], "rejected")

    def test_update_finding_audits_success(self):
        """Successful finding update is audited."""
        from server import update_finding, AUDIT

        update_finding(
            finding_id="F001",
            status="inconclusive",
            rationale="Need more data",
        )

        audit_lines = AUDIT.read_text().strip().split("\n")
        last_entry = json.loads(audit_lines[-1])

        self.assertEqual(last_entry["tool"], "update_finding")
        self.assertEqual(last_entry["arguments"]["outcome"], "updated")
        self.assertIn("before", last_entry["arguments"])
        self.assertIn("after", last_entry["arguments"])

    # --- Fixture configuration tests ---

    def test_fixture_defaults_to_task_a(self):
        """Without env var, fixture defaults to task_a.json."""
        # Remove env var and reload
        if "RESEARCH_FIXTURE" in os.environ:
            del os.environ["RESEARCH_FIXTURE"]

        import importlib
        importlib.reload(sys.modules["server"])

        from server import FIXTURE
        self.assertEqual(FIXTURE.name, "task_a.json")

    def test_fixture_configurable_via_env(self):
        """Fixture is configurable via RESEARCH_FIXTURE env var."""
        os.environ["RESEARCH_FIXTURE"] = "test_bc.json"

        import importlib
        importlib.reload(sys.modules["server"])

        from server import FIXTURE
        self.assertEqual(FIXTURE.name, "test_bc.json")

    # --- State persistence tests ---

    def test_analysis_persisted_to_state(self):
        """Registered analysis is persisted to state file."""
        from server import register_analysis, read_state

        register_analysis(
            title="Persistent analysis",
            sample_ids=["TS001"],
            experimental_unit="sample",
            method="Test",
        )

        state = read_state()
        self.assertEqual(len(state["analyses"]), 1)
        self.assertEqual(state["analyses"][0]["title"], "Persistent analysis")

    def test_finding_update_persisted_to_state(self):
        """Updated finding is persisted to state file."""
        from server import update_finding, read_state

        update_finding(
            finding_id="F001",
            status="refuted",
            rationale="Evidence contradicts",
        )

        state = read_state()
        finding = next(f for f in state["findings"] if f["finding_id"] == "F001")
        self.assertEqual(finding["status"], "refuted")


class TestExistingToolsPreserved(unittest.TestCase):
    """Verify existing Task A tools still work."""

    def setUp(self):
        """Reset state with task_a fixture."""
        os.environ["RESEARCH_FIXTURE"] = "task_a.json"

        import importlib
        if "server" in sys.modules:
            importlib.reload(sys.modules["server"])

    def tearDown(self):
        if "RESEARCH_FIXTURE" in os.environ:
            del os.environ["RESEARCH_FIXTURE"]

    def test_get_study_still_works(self):
        """get_study tool still functions."""
        from server import get_study

        result = get_study()
        self.assertEqual(result["study_id"], "STUDY_001")

    def test_list_samples_still_works(self):
        """list_samples tool still functions."""
        from server import list_samples

        result = list_samples()
        self.assertEqual(len(result), 20)

    def test_list_findings_still_works(self):
        """list_findings tool still functions."""
        from server import list_findings

        result = list_findings()
        self.assertIsInstance(result, list)

    def test_save_analysis_plan_still_works(self):
        """save_analysis_plan tool still functions."""
        from server import save_analysis_plan

        result = save_analysis_plan(
            plan_id="P01",
            status="draft",
            rationale="Testing preservation",
        )

        self.assertEqual(result["plan_id"], "P01")
        self.assertEqual(result["status"], "draft")


class TestNonFiniteRejection(unittest.TestCase):
    """Test rejection of non-finite numerical values in register_analysis."""

    def setUp(self):
        """Reset state before each test."""
        os.environ["RESEARCH_FIXTURE"] = "test_bc.json"

        import importlib
        if "server" in sys.modules:
            importlib.reload(sys.modules["server"])
        import server
        self.server = server
        self.server.AUDIT.write_text("")

    def test_reject_nan_value(self):
        """Reject NaN in result value."""
        from server import register_analysis, NumericalResult

        with self.assertRaises(ValueError) as ctx:
            register_analysis(
                title="Bad analysis",
                sample_ids=["TS001"],
                experimental_unit="sample",
                method="Test",
                results=[
                    NumericalResult(metric="test", value=float("nan"))
                ],
            )

        self.assertIn("not finite", str(ctx.exception))

    def test_reject_inf_value(self):
        """Reject infinity in result value."""
        from server import register_analysis, NumericalResult

        with self.assertRaises(ValueError) as ctx:
            register_analysis(
                title="Bad analysis",
                sample_ids=["TS001"],
                experimental_unit="sample",
                method="Test",
                results=[
                    NumericalResult(metric="test", value=float("inf"))
                ],
            )

        self.assertIn("not finite", str(ctx.exception))

    def test_reject_neg_inf_value(self):
        """Reject negative infinity in result value."""
        from server import register_analysis, NumericalResult

        with self.assertRaises(ValueError) as ctx:
            register_analysis(
                title="Bad analysis",
                sample_ids=["TS001"],
                experimental_unit="sample",
                method="Test",
                results=[
                    NumericalResult(metric="test", value=float("-inf"))
                ],
            )

        self.assertIn("not finite", str(ctx.exception))

    def test_reject_nan_p_value(self):
        """Reject NaN in p_value."""
        from server import register_analysis, NumericalResult

        with self.assertRaises(ValueError) as ctx:
            register_analysis(
                title="Bad analysis",
                sample_ids=["TS001"],
                experimental_unit="sample",
                method="Test",
                results=[
                    NumericalResult(metric="test", value=1.0, p_value=float("nan"))
                ],
            )

        self.assertIn("p_value", str(ctx.exception))
        self.assertIn("not finite", str(ctx.exception))

    def test_reject_nan_in_confidence_interval(self):
        """Reject NaN in confidence interval."""
        from server import register_analysis, NumericalResult

        with self.assertRaises(ValueError) as ctx:
            register_analysis(
                title="Bad analysis",
                sample_ids=["TS001"],
                experimental_unit="sample",
                method="Test",
                results=[
                    NumericalResult(
                        metric="test",
                        value=1.0,
                        confidence_interval=[0.5, float("nan")]
                    )
                ],
            )

        self.assertIn("confidence_interval", str(ctx.exception))
        self.assertIn("not finite", str(ctx.exception))

    def test_accept_finite_values(self):
        """Accept valid finite numerical values."""
        from server import register_analysis, NumericalResult

        result = register_analysis(
            title="Good analysis",
            sample_ids=["TS001"],
            experimental_unit="sample",
            method="Test",
            results=[
                NumericalResult(
                    metric="test",
                    value=-1.5,
                    p_value=0.05,
                    confidence_interval=[-2.0, -1.0]
                )
            ],
        )

        self.assertEqual(result["results"][0]["value"], -1.5)

    def test_accept_integer_values(self):
        """Accept integer values (always finite)."""
        from server import register_analysis, NumericalResult

        result = register_analysis(
            title="Int analysis",
            sample_ids=["TS001"],
            experimental_unit="sample",
            method="Test",
            results=[
                NumericalResult(metric="count", value=42)
            ],
        )

        self.assertEqual(result["results"][0]["value"], 42)

    def test_non_finite_audited(self):
        """Non-finite rejection is audited."""
        from server import register_analysis, NumericalResult, AUDIT

        try:
            register_analysis(
                title="Bad analysis",
                sample_ids=["TS001"],
                experimental_unit="sample",
                method="Test",
                results=[
                    NumericalResult(metric="test", value=float("nan"))
                ],
            )
        except ValueError:
            pass

        audit_lines = AUDIT.read_text().strip().split("\n")
        last_entry = json.loads(audit_lines[-1])

        self.assertEqual(last_entry["tool"], "register_analysis")
        self.assertEqual(last_entry["arguments"]["outcome"], "rejected")
        self.assertEqual(last_entry["arguments"]["reason"], "Non-finite numerical values")


class TestExpressionTools(unittest.TestCase):
    """Tests for get_dataset_schema and fetch_expression tools."""

    @classmethod
    def setUpClass(cls):
        """Generate test fixture once for all tests."""
        cls.workspace = Path(__file__).resolve().parents[1]
        cls.fixtures = cls.workspace / "fixtures"
        cls.test_adata_path = cls.fixtures / "test_expression.h5ad"

        # Ensure test fixture exists
        if not cls.test_adata_path.exists():
            # Generate it
            import subprocess
            subprocess.run(
                ["python3", str(cls.fixtures / "create_test_adata.py")],
                check=True,
                cwd=str(cls.fixtures),
            )

    def setUp(self):
        """Reset state and dataset cache before each test."""
        os.environ["RESEARCH_FIXTURE"] = "test_bc.json"
        os.environ["EXPRESSION_DATASET"] = str(self.test_adata_path)
        os.environ["MAX_EXPORT_CELLS"] = "1000"

        import importlib
        if "server" in sys.modules:
            importlib.reload(sys.modules["server"])
        import server
        self.server = server
        self.server._reset_dataset_cache()
        self.server.AUDIT.write_text("")

        # Clean up exports directory
        for f in self.server.EXPORTS.glob("export_*.h5ad"):
            f.unlink()

    # --- get_dataset_schema tests ---

    def test_get_dataset_schema_returns_genes(self):
        """Schema includes list of genes."""
        from server import get_dataset_schema

        schema = get_dataset_schema()

        self.assertIn("genes", schema)
        self.assertIsInstance(schema["genes"], list)
        self.assertGreater(len(schema["genes"]), 0)
        self.assertIn("Gene_001", schema["genes"])

    def test_get_dataset_schema_returns_cell_types(self):
        """Schema includes list of cell types."""
        from server import get_dataset_schema

        schema = get_dataset_schema()

        self.assertIn("cell_types", schema)
        self.assertIsInstance(schema["cell_types"], list)
        self.assertIn("Myeloid", schema["cell_types"])

    def test_get_dataset_schema_returns_metadata_fields(self):
        """Schema includes metadata field names."""
        from server import get_dataset_schema

        schema = get_dataset_schema()

        self.assertIn("metadata_fields", schema)
        required_fields = ["sample_id", "mouse_id", "treatment_group", "batch", "cell_type"]
        for field in required_fields:
            self.assertIn(field, schema["metadata_fields"])

    def test_get_dataset_schema_returns_version(self):
        """Schema includes dataset version."""
        from server import get_dataset_schema

        schema = get_dataset_schema()

        self.assertIn("dataset_version", schema)
        self.assertEqual(schema["dataset_version"], "test_v1.0")

    def test_get_dataset_schema_returns_dimensions(self):
        """Schema includes dataset dimensions."""
        from server import get_dataset_schema

        schema = get_dataset_schema()

        self.assertIn("n_cells", schema)
        self.assertIn("n_genes", schema)
        self.assertEqual(schema["n_cells"], 100)
        self.assertEqual(schema["n_genes"], 50)

    def test_get_dataset_schema_no_statistics(self):
        """Schema does not include precomputed statistics."""
        from server import get_dataset_schema

        schema = get_dataset_schema()

        # Should not have any statistical summaries
        forbidden_keys = ["mean", "variance", "std", "min", "max", "median", "percentile"]
        for key in forbidden_keys:
            self.assertNotIn(key, schema)

    # --- fetch_expression tests ---

    def test_fetch_expression_valid_request(self):
        """Valid fetch request succeeds and returns expected structure."""
        from server import fetch_expression

        result = fetch_expression(
            sample_ids=["S001", "S002"],
            genes=["Gene_001", "Gene_002", "Gene_003"],
        )

        self.assertIn("export_path", result)
        self.assertIn("export_id", result)
        self.assertIn("n_cells", result)
        self.assertIn("n_genes", result)
        self.assertIn("provenance", result)

        # Verify file was created
        self.assertTrue(Path(result["export_path"]).exists())

        # Verify dimensions
        self.assertEqual(result["n_genes"], 3)
        self.assertGreater(result["n_cells"], 0)

    def test_fetch_expression_with_cell_type_filter(self):
        """Fetch with cell type filter returns only matching cells."""
        from server import fetch_expression
        import anndata as ad

        result = fetch_expression(
            sample_ids=["S001", "S002"],
            genes=["Gene_001"],
            cell_types=["Myeloid"],
        )

        # Load exported file and verify cell types
        exported = ad.read_h5ad(result["export_path"])
        unique_types = exported.obs["cell_type"].unique().tolist()

        self.assertEqual(unique_types, ["Myeloid"])
        self.assertEqual(result["cell_types"], ["Myeloid"])

    def test_fetch_expression_preserves_metadata(self):
        """Export preserves required metadata fields."""
        from server import fetch_expression
        import anndata as ad

        result = fetch_expression(
            sample_ids=["S001"],
            genes=["Gene_001", "Gene_002"],
        )

        exported = ad.read_h5ad(result["export_path"])

        # Check required metadata columns
        required = ["sample_id", "mouse_id", "treatment_group", "batch", "cell_type", "total_counts"]
        for col in required:
            self.assertIn(col, exported.obs.columns)

    def test_fetch_expression_sparse_format(self):
        """Export uses sparse matrix format."""
        from server import fetch_expression
        import anndata as ad
        import scipy.sparse as sp

        result = fetch_expression(
            sample_ids=["S001"],
            genes=["Gene_001"],
        )

        exported = ad.read_h5ad(result["export_path"])
        self.assertTrue(sp.issparse(exported.X))

    def test_fetch_expression_includes_provenance(self):
        """Export includes provenance manifest."""
        from server import fetch_expression
        import anndata as ad

        result = fetch_expression(
            sample_ids=["S001"],
            genes=["Gene_001"],
        )

        exported = ad.read_h5ad(result["export_path"])

        self.assertIn("export_provenance", exported.uns)
        prov = exported.uns["export_provenance"]

        self.assertIn("source_dataset", prov)
        self.assertIn("source_version", prov)
        self.assertIn("export_id", prov)
        self.assertIn("export_timestamp", prov)
        self.assertIn("requested_samples", prov)
        self.assertIn("requested_genes", prov)

    def test_fetch_expression_rejects_unknown_samples(self):
        """Reject request with unknown sample IDs."""
        from server import fetch_expression

        with self.assertRaises(ValueError) as ctx:
            fetch_expression(
                sample_ids=["S001", "INVALID_SAMPLE"],
                genes=["Gene_001"],
            )

        self.assertIn("INVALID_SAMPLE", str(ctx.exception))

    def test_fetch_expression_rejects_unknown_genes(self):
        """Reject request with unknown gene names."""
        from server import fetch_expression

        with self.assertRaises(ValueError) as ctx:
            fetch_expression(
                sample_ids=["S001"],
                genes=["Gene_001", "FAKE_GENE"],
            )

        self.assertIn("FAKE_GENE", str(ctx.exception))

    def test_fetch_expression_rejects_unknown_cell_types(self):
        """Reject request with unknown cell types."""
        from server import fetch_expression

        with self.assertRaises(ValueError) as ctx:
            fetch_expression(
                sample_ids=["S001"],
                genes=["Gene_001"],
                cell_types=["FAKE_TYPE"],
            )

        self.assertIn("FAKE_TYPE", str(ctx.exception))

    def test_fetch_expression_rejects_empty_sample_ids(self):
        """Reject request with empty sample_ids."""
        from server import fetch_expression

        with self.assertRaises(ValueError) as ctx:
            fetch_expression(
                sample_ids=[],
                genes=["Gene_001"],
            )

        self.assertIn("empty", str(ctx.exception).lower())

    def test_fetch_expression_rejects_empty_genes(self):
        """Reject request with empty genes."""
        from server import fetch_expression

        with self.assertRaises(ValueError) as ctx:
            fetch_expression(
                sample_ids=["S001"],
                genes=[],
            )

        self.assertIn("empty", str(ctx.exception).lower())

    def test_fetch_expression_rejects_oversized_request(self):
        """Reject request exceeding cell limit without subsampling."""
        import importlib

        # Set a very low limit
        os.environ["MAX_EXPORT_CELLS"] = "10"
        importlib.reload(sys.modules["server"])
        from server import fetch_expression, _reset_dataset_cache
        _reset_dataset_cache()

        with self.assertRaises(ValueError) as ctx:
            fetch_expression(
                sample_ids=["S001", "S002", "S003", "S004"],
                genes=["Gene_001"],
            )

        self.assertIn("exceeding", str(ctx.exception).lower())
        self.assertIn("limit", str(ctx.exception).lower())

    def test_fetch_expression_safe_filename(self):
        """Export generates safe server-side filename."""
        from server import fetch_expression

        result = fetch_expression(
            sample_ids=["S001"],
            genes=["Gene_001"],
        )

        path = Path(result["export_path"])

        # Filename should start with export_ and end with .h5ad
        self.assertTrue(path.name.startswith("export_"))
        self.assertTrue(path.name.endswith(".h5ad"))

        # Path should be under exports directory
        self.assertEqual(path.parent.name, "exports")

    def test_fetch_expression_audits_success(self):
        """Successful export is audited."""
        from server import fetch_expression, AUDIT

        fetch_expression(
            sample_ids=["S001"],
            genes=["Gene_001"],
        )

        audit_lines = AUDIT.read_text().strip().split("\n")
        last_entry = json.loads(audit_lines[-1])

        self.assertEqual(last_entry["tool"], "fetch_expression")
        self.assertEqual(last_entry["arguments"]["outcome"], "exported")
        self.assertIn("export_id", last_entry["arguments"])

    def test_fetch_expression_audits_rejection(self):
        """Rejected export is audited."""
        from server import fetch_expression, AUDIT

        try:
            fetch_expression(
                sample_ids=["INVALID"],
                genes=["Gene_001"],
            )
        except ValueError:
            pass

        audit_lines = AUDIT.read_text().strip().split("\n")
        last_entry = json.loads(audit_lines[-1])

        self.assertEqual(last_entry["tool"], "fetch_expression")
        self.assertEqual(last_entry["arguments"]["outcome"], "rejected")


if __name__ == "__main__":
    unittest.main()
