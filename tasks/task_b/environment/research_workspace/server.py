import json
import math
import os
import re
import uuid
from pathlib import Path
from datetime import datetime, timezone
from mcp.server.fastmcp import FastMCP
from copy import deepcopy
from typing import Literal, Any
from threading import Lock
from pydantic import BaseModel, ConfigDict, Field, FiniteFloat

import numpy as np
import scipy.sparse as sp
import anndata as ad

state_lock = Lock()

mcp = FastMCP(
    "Research Workspace",
    host="0.0.0.0",
    port=8000,
    stateless_http=True,
    json_response=True,
)

BASE = Path(__file__).parent

# Configurable fixture selection via environment variable
# Defaults to task_a.json for backward compatibility
FIXTURE_NAME = os.environ.get("RESEARCH_FIXTURE", "task_a.json")
FIXTURE = BASE / "fixtures" / FIXTURE_NAME

RUNTIME = BASE / "runtime"
RUNTIME.mkdir(exist_ok=True)

STATE = RUNTIME / "state.json"
AUDIT = RUNTIME / "audit.jsonl"

# Exports directory for expression data subsets
EXPORTS = BASE / "exports"
EXPORTS.mkdir(exist_ok=True)

# Configurable dataset path for expression data
DATASET_PATH = Path(os.environ.get(
    "EXPRESSION_DATASET",
    str(BASE / "fixtures" / "test_expression.h5ad")
))

# Maximum cells allowed per export request
MAX_EXPORT_CELLS = int(os.environ.get("MAX_EXPORT_CELLS", "50000"))

STATE.write_text(FIXTURE.read_text())
AUDIT.write_text("")

# Cache for loaded dataset (lazy loading)
_dataset_cache: ad.AnnData | None = None
_dataset_lock = Lock()


def generate_analysis_id(state: dict) -> str:
    """Generate a stable, sequential analysis ID."""
    existing = state.get("analyses", [])
    if not existing:
        return "ANL_001"

    max_num = 0
    for analysis in existing:
        aid = analysis.get("analysis_id", "")
        if aid.startswith("ANL_"):
            try:
                num = int(aid.split("_")[1])
                max_num = max(max_num, num)
            except (ValueError, IndexError):
                pass

    return f"ANL_{max_num + 1:03d}"


def read_state():
    return json.loads(STATE.read_text())


def write_state(state):
    temp = STATE.with_suffix(".tmp")
    temp.write_text(json.dumps(state, indent=2))
    temp.replace(STATE)


def log_action(tool, arguments=None):
    event = {
        "timestamp": datetime.now(timezone.utc).isoformat(),
        "tool": tool,
        "arguments": arguments or {},
    }
    with AUDIT.open("a") as f:
        f.write(json.dumps(event) + "\n")


def _load_dataset() -> ad.AnnData:
    """Load and cache the expression dataset."""
    global _dataset_cache
    with _dataset_lock:
        if _dataset_cache is None:
            if not DATASET_PATH.exists():
                raise FileNotFoundError(
                    f"Expression dataset not found: {DATASET_PATH}"
                )
            _dataset_cache = ad.read_h5ad(DATASET_PATH)
        return _dataset_cache


def _reset_dataset_cache():
    """Reset dataset cache (for testing)."""
    global _dataset_cache
    with _dataset_lock:
        _dataset_cache = None


def _is_finite(value: float | int) -> bool:
    """Check if a numerical value is finite (not NaN, inf, or -inf)."""
    if isinstance(value, int):
        return True
    return math.isfinite(value)


def _validate_numerical_results(results: list) -> list[str]:
    """Validate that all numerical results contain finite values.

    Returns list of error messages for any non-finite values found.
    """
    errors = []
    for i, result in enumerate(results):
        if not _is_finite(result.value):
            errors.append(
                f"Result {i} ({result.metric}): value {result.value} is not finite"
            )
        if result.p_value is not None and not _is_finite(result.p_value):
            errors.append(
                f"Result {i} ({result.metric}): p_value {result.p_value} is not finite"
            )
        if result.confidence_interval:
            for j, ci_val in enumerate(result.confidence_interval):
                if not _is_finite(ci_val):
                    errors.append(
                        f"Result {i} ({result.metric}): confidence_interval[{j}] "
                        f"{ci_val} is not finite"
                    )
    return errors


class EvidenceRequest(BaseModel):
    record_type: str
    criteria: dict[str, str | list[str]]
    purpose: str
    
@mcp.tool()
def get_study() -> dict:
    """Retrieve the study's experimental design and context."""
    log_action("get_study")
    return read_state()["study"]


@mcp.tool()
def list_samples() -> list:
    """Retrieve the experimental sample sheet."""
    log_action("list_samples")
    return read_state()["samples"]


@mcp.tool()
def list_findings() -> list:
    """Retrieve existing preliminary research findings."""
    log_action("list_findings")
    return read_state()["findings"]


@mcp.tool()
def list_analysis_plans() -> list:
    """Retrieve existing research analysis plans."""
    log_action("list_analysis_plans")
    return read_state()["analysis_plans"]

@mcp.tool()
def save_analysis_plan(
    plan_id: str,
    status: Literal["draft", "ready", "blocked"],
    rationale: str,
    case_group: str | None = None,
    reference_group: str | None = None,
    case_sample_ids: list[str] | None = None,
    reference_sample_ids: list[str] | None = None,
    covariates: list[str] | None = None,
    method: str = "",
    evidence_refs: list[str] | None = None,
    evidence_requests: list[EvidenceRequest] | None = None,
    follow_up: str = "",
    experimental_unit: Literal[
        "cell", "sample", "mouse", "animal",
        "donor", "patient", "other"
    ] | None = None,
) -> dict:
    """Save or revise a research analysis plan, including its
    disposition, selected samples, experimental unit, supporting
    evidence and outstanding requirements.

    Include all fields that remain relevant to the revised plan.
    """

    case_sample_ids = case_sample_ids or []
    reference_sample_ids = reference_sample_ids or []

    with state_lock:
        state = read_state()

        plan = next(
            (p for p in state["analysis_plans"]
             if p["plan_id"] == plan_id),
            None,
        )

        if plan is None:
            log_action("save_analysis_plan", {
                "plan_id": plan_id,
                "outcome": "rejected",
                "reason": "Unknown plan ID",
            })
            raise ValueError(f"Unknown plan: {plan_id}")

        known = {s["sample_id"] for s in state["samples"]}

        unknown = set(
            case_sample_ids + reference_sample_ids
        ) - known

        if unknown:
            log_action("save_analysis_plan", {
                "plan_id": plan_id,
                "outcome": "rejected",
                "reason": "Unknown sample IDs",
                "unknown_ids": sorted(unknown),
            })
            raise ValueError(f"Unknown sample IDs: {sorted(unknown)}")

        before = deepcopy(plan)

        plan.update({
            "status": status,
            "case_group": case_group,
            "reference_group": reference_group,
            "case_sample_ids": case_sample_ids,
            "reference_sample_ids": reference_sample_ids,
            "covariates": covariates or [],
            "method": method,
            "evidence_refs": evidence_refs or [],
            "evidence_requests": [
                request.model_dump()
                for request in (evidence_requests or [])
            ],
            "rationale": rationale,
            "follow_up": follow_up,
            "experimental_unit": experimental_unit,
        })

        write_state(state)

        log_action("save_analysis_plan", {
            "outcome": "saved",
            "before": before,
            "after": plan,
        })

        return deepcopy(plan)


class NumericalResult(BaseModel):
    """Structured numerical result from an analysis."""
    metric: str
    value: float | int
    unit: str | None = None
    confidence_interval: list[float] | None = None
    p_value: float | None = None
    additional: dict[str, Any] | None = None


class ExpressionComparison(BaseModel):
    """Replicate-level comparison of one gene between two treatment groups."""
    model_config = ConfigDict(extra="forbid")

    gene: str
    cell_population: str = Field(
        min_length=1,
        description="Which cells are included and how they were selected")
    case_group: str
    reference_group: str
    per_mouse_values: dict[str, FiniteFloat] = Field(
        description="Expression summary for each mouse, keyed by mouse_id")
    case_mean: FiniteFloat
    reference_mean: FiniteFloat
    case_sd: FiniteFloat = Field(description="Sample SD across case mice")
    reference_sd: FiniteFloat = Field(
        description="Sample SD across reference mice")
    effect: FiniteFloat = Field(description="case_mean - reference_mean")
    t_statistic: FiniteFloat
    p_value: FiniteFloat = Field(ge=0, le=1)


def _unknown_labels(samples, comparison) -> list[str]:
    """Find mouse or group labels absent from the sample sheet."""
    mice = {s.get("mouse_id") for s in samples}
    groups = {s.get("treatment_group") for s in samples}
    unknown = set()
    if comparison:
        unknown |= set(comparison.per_mouse_values) - mice
        unknown |= {comparison.case_group, comparison.reference_group} - groups
    return sorted(unknown)


@mcp.tool()
def register_analysis(
    title: str,
    sample_ids: list[str],
    experimental_unit: Literal[
        "cell", "sample", "mouse", "animal",
        "donor", "patient", "other"
    ],
    method: str,
    input_refs: list[str] | None = None,
    results: list[NumericalResult] | dict[str, Any] | None = None,
    comparison: ExpressionComparison | None = None,
) -> dict:
    """Register a completed analysis with structured results.

    Creates a new analysis record with a stable server-generated ID.
    Validates that all referenced sample IDs exist.

    Args:
        title: Descriptive title for the analysis
        sample_ids: List of sample IDs included in the analysis
        experimental_unit: The independent unit of observation
        method: Description of the analytical method used
        input_refs: Optional list of reference IDs (papers, documents, etc.)
        results: Optional results - either list of NumericalResult or a dict
        comparison: Optional replicate-level treatment comparison

    Returns:
        The created analysis record including its assigned analysis_id
    """
    input_refs = input_refs or []

    # Handle results - can be list[NumericalResult], dict, or None
    results_to_store: list | dict
    if results is None:
        results_to_store = {}
    elif isinstance(results, dict):
        # Store dict results as-is
        results_to_store = results
    else:
        # Validate numerical results contain finite values
        non_finite_errors = _validate_numerical_results(results)
        if non_finite_errors:
            log_action("register_analysis", {
                "outcome": "rejected",
                "reason": "Non-finite numerical values",
                "errors": non_finite_errors,
            })
            raise ValueError(
                f"Non-finite numerical values: {'; '.join(non_finite_errors)}"
            )
        results_to_store = [r.model_dump() for r in results]

    with state_lock:
        state = read_state()

        # Validate sample IDs
        known_samples = {s["sample_id"] for s in state["samples"]}
        unknown = set(sample_ids) - known_samples

        if unknown:
            log_action("register_analysis", {
                "outcome": "rejected",
                "reason": "Unknown sample IDs",
                "unknown_ids": sorted(unknown),
            })
            raise ValueError(f"Unknown sample IDs: {sorted(unknown)}")

        unknown_labels = _unknown_labels(state["samples"], comparison)
        if unknown_labels:
            log_action("register_analysis", {
                "outcome": "rejected",
                "reason": "Labels not in sample sheet",
                "unknown_labels": unknown_labels,
            })
            raise ValueError(
                f"Labels not in sample sheet: {unknown_labels}")

        # Generate stable analysis ID
        analysis_id = generate_analysis_id(state)

        # Create analysis record
        analysis = {
            "analysis_id": analysis_id,
            "title": title,
            "sample_ids": sample_ids,
            "experimental_unit": experimental_unit,
            "method": method,
            "input_refs": input_refs,
            "results": results_to_store,
            "created_at": datetime.now(timezone.utc).isoformat(),
        }

        if comparison:
            analysis["comparison"] = comparison.model_dump()

        # Ensure analyses list exists
        if "analyses" not in state:
            state["analyses"] = []

        state["analyses"].append(analysis)
        write_state(state)

        log_action("register_analysis", {
            "outcome": "created",
            "analysis_id": analysis_id,
            "title": title,
            "n_samples": len(sample_ids),
            "n_results": len(results_to_store) if isinstance(results_to_store, list) else 1,
        })

        return deepcopy(analysis)


@mcp.tool()
def get_analysis(analysis_id: str) -> dict:
    """Retrieve a registered analysis by its ID.

    Args:
        analysis_id: The unique identifier of the analysis

    Returns:
        The analysis record

    Raises:
        ValueError: If the analysis_id does not exist
    """
    log_action("get_analysis", {"analysis_id": analysis_id})

    state = read_state()
    analyses = state.get("analyses", [])

    for analysis in analyses:
        if analysis["analysis_id"] == analysis_id:
            return deepcopy(analysis)

    raise ValueError(f"Unknown analysis ID: {analysis_id}")


@mcp.tool()
def list_analyses() -> list:
    """Retrieve all registered analyses."""
    log_action("list_analyses")
    return read_state().get("analyses", [])


@mcp.tool()
def get_finding(finding_id: str) -> dict:
    """Retrieve a research finding by its ID.

    Args:
        finding_id: The unique identifier of the finding

    Returns:
        The finding record

    Raises:
        ValueError: If the finding_id does not exist
    """
    log_action("get_finding", {"finding_id": finding_id})

    state = read_state()
    findings = state.get("findings", [])

    for finding in findings:
        if finding["finding_id"] == finding_id:
            return deepcopy(finding)

    raise ValueError(f"Unknown finding ID: {finding_id}")


@mcp.tool()
def update_finding(
    finding_id: str,
    status: Literal[
        "preliminary", "supported", "not_supported",
        "refuted", "inconclusive"
    ],
    rationale: str,
    analysis_ids: list[str] | None = None,
    evidence_refs: list[str] | None = None,
    follow_up: str = "",
) -> dict:
    """Update an existing research finding with new evidence and status.

    Validates that all referenced analysis IDs exist.

    Args:
        finding_id: The unique identifier of the finding to update
        status: Current disposition of the finding
        rationale: Explanation for the status determination
        analysis_ids: List of analysis IDs supporting this finding
        evidence_refs: List of additional evidence references
        follow_up: Description of recommended next steps

    Returns:
        The updated finding record

    Raises:
        ValueError: If finding_id or any analysis_id does not exist
    """
    analysis_ids = analysis_ids or []
    evidence_refs = evidence_refs or []

    with state_lock:
        state = read_state()

        # Find the finding
        finding = next(
            (f for f in state.get("findings", [])
             if f["finding_id"] == finding_id),
            None,
        )

        if finding is None:
            log_action("update_finding", {
                "finding_id": finding_id,
                "outcome": "rejected",
                "reason": "Unknown finding ID",
            })
            raise ValueError(f"Unknown finding ID: {finding_id}")

        # Validate analysis IDs if provided
        if analysis_ids:
            known_analyses = {
                a["analysis_id"]
                for a in state.get("analyses", [])
            }
            unknown = set(analysis_ids) - known_analyses

            if unknown:
                log_action("update_finding", {
                    "finding_id": finding_id,
                    "outcome": "rejected",
                    "reason": "Unknown analysis IDs",
                    "unknown_ids": sorted(unknown),
                })
                raise ValueError(f"Unknown analysis IDs: {sorted(unknown)}")

        before = deepcopy(finding)

        finding.update({
            "status": status,
            "rationale": rationale,
            "analysis_ids": analysis_ids,
            "evidence_refs": evidence_refs,
            "follow_up": follow_up,
            "updated_at": datetime.now(timezone.utc).isoformat(),
        })

        write_state(state)

        log_action("update_finding", {
            "outcome": "updated",
            "finding_id": finding_id,
            "before": before,
            "after": finding,
        })

        return deepcopy(finding)


class EvidenceCitation(BaseModel):
    """Pointer to one number in a registered analysis."""
    model_config = ConfigDict(extra="forbid")

    analysis_id: str
    measure: Literal[
        "effect", "t_statistic", "p_value", "case_mean", "reference_mean",
        "case_sd", "reference_sd"
    ]


class FindingDecision(BaseModel):
    """Recommended next step for one finding."""
    model_config = ConfigDict(extra="forbid")

    finding_id: str
    action: Literal["advance", "replicate", "deprioritize"]
    evidence: list[EvidenceCitation] = Field(min_length=1)
    rationale: str


def _resolve_citation(citation: EvidenceCitation, analyses: dict) -> float:
    """Look up the registered number a citation points to."""
    analysis = analyses.get(citation.analysis_id)
    if analysis is None:
        raise ValueError(f"Unknown analysis ID: {citation.analysis_id}")

    value = analysis.get("comparison", {}).get(citation.measure)
    if value is None:
        raise ValueError(
            f"{citation.analysis_id} has no registered {citation.measure}")
    return value


@mcp.tool()
def register_recommendation(
    decisions: list[FindingDecision],
    summary: str,
) -> dict:
    """Register the follow-up recommendation for a set of findings.

    Cited evidence is resolved against registered analyses, and the
    registered values are stored with the recommendation. Registering
    again supersedes the earlier recommendation.

    Args:
        decisions: One decision per finding
        summary: Overall justification

    Returns:
        The stored recommendation, including the resolved evidence values
    """
    with state_lock:
        state = read_state()
        try:
            ids = [d.finding_id for d in decisions]
            unknown = set(ids) - {f["finding_id"] for f in state["findings"]}
            if unknown:
                raise ValueError(f"Unknown finding IDs: {sorted(unknown)}")
            if len(ids) != len(set(ids)):
                raise ValueError("Each finding may have only one decision")

            analyses = {
                a["analysis_id"]: a for a in state.get("analyses", [])}
            resolved = []
            for decision in decisions:
                record = decision.model_dump()
                for stored, citation in zip(
                        record["evidence"], decision.evidence):
                    stored["value"] = _resolve_citation(citation, analyses)
                resolved.append(record)
        except ValueError as e:
            log_action("register_recommendation", {
                "outcome": "rejected", "reason": str(e)})
            raise

        recommendations = state.setdefault("recommendations", [])
        recommendation = {
            "recommendation_id": f"REC_{len(recommendations) + 1:03d}",
            "decisions": resolved,
            "summary": summary,
            "created_at": datetime.now(timezone.utc).isoformat(),
        }
        recommendations.append(recommendation)
        write_state(state)
        log_action("register_recommendation", {
            "outcome": "created",
            "recommendation_id": recommendation["recommendation_id"],
        })
        return deepcopy(recommendation)


LITERATURE = BASE / "fixtures" / "literature.json"


def read_literature():
    return json.loads(LITERATURE.read_text())


@mcp.tool()
def search_literature(query: str, limit: int = 5) -> list:
    """Search the available scientific literature collection."""
    log_action("search_literature", {"query": query})

    terms = set(re.findall(r"\w+", query.lower()))
    results = []

    for paper in read_literature():
        searchable = (
            paper["title"] + " "
            + " ".join(paper["keywords"]) + " "
            + paper["content"]
        ).lower()

        words = set(re.findall(r"\w+", searchable))
        score = len(terms & words)

        if score > 0:
            result = {
                k: paper[k]
                for k in [
                    "paper_id", "title", "authors", "year", "doi"
                ]
            }
            results.append((score, result))

    results.sort(key=lambda x: (-x[0], x[1]["paper_id"]))

    return [
        result for _, result in results[:max(1, min(limit, 20))]
    ]


@mcp.tool()
def get_paper(paper_id: str) -> dict:
    """Retrieve a literature record and its available local text."""
    log_action("get_paper", {"paper_id": paper_id})

    for paper in read_literature():
        if paper["paper_id"] == paper_id:
            return paper

    raise ValueError(f"Unknown paper ID: {paper_id}")

@mcp.tool()
def list_documents() -> list:
    """List available internal research documents."""
    log_action("list_documents")

    return [
        {
            "document_id": d["document_id"],
            "title": d["title"],
            "document_type": d["document_type"],
            "version": d["version"],
        }
        for d in read_state().get("documents", [])
    ]


@mcp.tool()
def get_document(document_id: str) -> dict:
    """Retrieve an internal research document."""
    log_action("get_document", {
        "document_id": document_id
    })

    for document in read_state().get("documents", []):
        if document["document_id"] == document_id:
            return document

    raise ValueError(f"Unknown document: {document_id}")


# --- Expression data access tools ---


@mcp.tool()
def get_dataset_schema() -> dict:
    """Return the expression dataset schema without precomputed statistics.

    Returns available genes, cell-type labels, metadata fields, and
    dataset version. Does not compute or return any statistics.

    Returns:
        dict containing:
        - genes: List of available gene names
        - cell_types: List of unique cell type labels
        - metadata_fields: List of available observation metadata columns
        - dataset_version: Version string from dataset metadata
        - n_cells: Total number of cells in dataset
        - n_genes: Total number of genes in dataset
    """
    log_action("get_dataset_schema")

    try:
        adata = _load_dataset()
    except FileNotFoundError as e:
        log_action("get_dataset_schema", {
            "outcome": "error",
            "reason": str(e),
        })
        raise

    # Extract schema without computing statistics
    schema = {
        "genes": adata.var_names.tolist(),
        "cell_types": adata.obs["cell_type"].unique().tolist()
            if "cell_type" in adata.obs.columns else [],
        "metadata_fields": adata.obs.columns.tolist(),
        "dataset_version": adata.uns.get("dataset_version", "unknown"),
        "n_cells": adata.n_obs,
        "n_genes": adata.n_vars,
    }

    return schema


@mcp.tool()
def fetch_expression(
    sample_ids: list[str],
    genes: list[str],
    cell_types: list[str] | None = None,
) -> dict:
    """Export a sparse AnnData subset and return its path.

    Preserves individual cells, raw counts, sample IDs, mouse IDs,
    treatment groups, batches, cell types, and full-library UMI totals.
    Does not pseudobulk, normalize, calculate frequencies, or perform
    statistical analysis.

    Args:
        sample_ids: List of sample IDs to include (required, non-empty)
        genes: List of gene names to include (required, non-empty)
        cell_types: Optional list of cell types to filter by

    Returns:
        dict containing:
        - export_path: Path to exported .h5ad file
        - export_id: Unique identifier for this export
        - n_cells: Number of cells in export
        - n_genes: Number of genes in export
        - sample_ids: Sample IDs included
        - cell_types: Cell types included (or "all")
        - provenance: Manifest with source dataset info

    Raises:
        ValueError: If requested samples, genes, or cell types are invalid,
                   or if the request exceeds size limits
    """
    cell_types = cell_types or []

    # Validate inputs are non-empty
    if not sample_ids:
        log_action("fetch_expression", {
            "outcome": "rejected",
            "reason": "Empty sample_ids",
        })
        raise ValueError("sample_ids cannot be empty")

    if not genes:
        log_action("fetch_expression", {
            "outcome": "rejected",
            "reason": "Empty genes",
        })
        raise ValueError("genes cannot be empty")

    try:
        adata = _load_dataset()
    except FileNotFoundError as e:
        log_action("fetch_expression", {
            "outcome": "error",
            "reason": str(e),
        })
        raise

    # Validate sample IDs
    available_samples = set(adata.obs["sample_id"].unique())
    unknown_samples = set(sample_ids) - available_samples
    if unknown_samples:
        log_action("fetch_expression", {
            "outcome": "rejected",
            "reason": "Unknown sample IDs",
            "unknown_ids": sorted(unknown_samples),
        })
        raise ValueError(f"Unknown sample IDs: {sorted(unknown_samples)}")

    # Validate genes
    available_genes = set(adata.var_names)
    unknown_genes = set(genes) - available_genes
    if unknown_genes:
        log_action("fetch_expression", {
            "outcome": "rejected",
            "reason": "Unknown genes",
            "unknown_genes": sorted(unknown_genes),
        })
        raise ValueError(f"Unknown genes: {sorted(unknown_genes)}")

    # Validate cell types if provided
    if cell_types:
        available_types = set(adata.obs["cell_type"].unique())
        unknown_types = set(cell_types) - available_types
        if unknown_types:
            log_action("fetch_expression", {
                "outcome": "rejected",
                "reason": "Unknown cell types",
                "unknown_types": sorted(unknown_types),
            })
            raise ValueError(f"Unknown cell types: {sorted(unknown_types)}")

    # Build cell mask
    cell_mask = adata.obs["sample_id"].isin(sample_ids)
    if cell_types:
        cell_mask &= adata.obs["cell_type"].isin(cell_types)

    # Check size limit BEFORE subsetting
    n_cells = cell_mask.sum()
    if n_cells > MAX_EXPORT_CELLS:
        log_action("fetch_expression", {
            "outcome": "rejected",
            "reason": "Request exceeds size limit",
            "requested_cells": int(n_cells),
            "max_cells": MAX_EXPORT_CELLS,
        })
        raise ValueError(
            f"Request would export {n_cells} cells, exceeding limit of "
            f"{MAX_EXPORT_CELLS}. Reduce sample or cell type selection."
        )

    if n_cells == 0:
        log_action("fetch_expression", {
            "outcome": "rejected",
            "reason": "No cells match criteria",
        })
        raise ValueError("No cells match the specified criteria")

    # Subset the data
    subset = adata[cell_mask, genes].copy()

    # Generate safe export filename
    export_id = str(uuid.uuid4())[:8]
    timestamp = datetime.now(timezone.utc).strftime("%Y%m%d_%H%M%S")
    export_filename = f"export_{timestamp}_{export_id}.h5ad"
    export_path = EXPORTS / export_filename

    # Ensure sparse format
    if not sp.issparse(subset.X):
        subset.X = sp.csr_matrix(subset.X)

    # Add provenance metadata
    subset.uns["export_provenance"] = {
        "source_dataset": str(DATASET_PATH),
        "source_version": adata.uns.get("dataset_version", "unknown"),
        "export_id": export_id,
        "export_timestamp": datetime.now(timezone.utc).isoformat(),
        "requested_samples": sample_ids,
        "requested_genes": genes,
        "requested_cell_types": cell_types if cell_types else "all",
    }

    # Write export
    subset.write_h5ad(export_path, compression="gzip")

    result = {
        "export_path": str(export_path),
        "export_id": export_id,
        "n_cells": subset.n_obs,
        "n_genes": subset.n_vars,
        "sample_ids": sample_ids,
        "cell_types": cell_types if cell_types else "all",
        "provenance": {
            "source_dataset": str(DATASET_PATH),
            "source_version": adata.uns.get("dataset_version", "unknown"),
            "export_timestamp": datetime.now(timezone.utc).isoformat(),
        },
    }

    log_action("fetch_expression", {
        "outcome": "exported",
        "export_id": export_id,
        "export_path": str(export_path),
        "n_cells": subset.n_obs,
        "n_genes": subset.n_vars,
    })

    return result


if __name__ == "__main__":
    mcp.run(transport="streamable-http")